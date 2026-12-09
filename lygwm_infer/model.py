"""Fixed forward operators for the LY-GWM A549 research preview."""
import math

import torch
from torch import nn
from torch.nn import functional as F


class FiveDProjection(nn.Module):
    """Five binary mode contractions, summed over two separable components."""

    def __init__(self):
        super().__init__()
        self.input_modes = (2,) * 5
        self.output_modes = (2,) * 5
        self.rank = 2
        self.contraction_order = [0, 1, 2, 3, 4]
        self.factors = nn.ParameterList([
            nn.Parameter(torch.empty(2, 2, 2), requires_grad=False)
            for _ in range(5)
        ])
        self.bias = nn.Parameter(torch.empty(32), requires_grad=False)

    def forward(self, x):
        if x.shape[-1] != 32:
            raise ValueError('The frozen projection requires 32 channels')
        leading = x.shape[:-1]
        state = x.reshape(-1, 1, *self.input_modes).expand(-1, self.rank, *self.input_modes)
        for k in self.contraction_order:
            factor = self.factors[k]
            axis = k + 2
            moved = state.movedim(axis, -1)
            shape = moved.shape
            state = torch.einsum('brni,roi->brno',
                moved.reshape(shape[0], self.rank, -1, shape[-1]), factor)
            state = state.reshape(*shape[:-1], self.output_modes[k]).movedim(-1, axis)
        return state.sum(1).reshape(*leading, 32) + self.bias


def aggregate(model, h):
    """Preserve coalesced neighbor order and destination blocks of 32."""
    graph = model.graph.coalesce()
    rows, cols = graph.indices().cpu()
    values = graph.values().cpu()
    nodes = graph.shape[0]
    counts = torch.bincount(rows, minlength=nodes)
    width = int(counts.max().item())
    model.graph_calls += 1
    if width == 0:
        return h * 0
    starts = counts.cumsum(0) - counts
    slots = torch.arange(len(rows), device=rows.device) - starts[rows]
    indices = torch.zeros((nodes, width), device=rows.device, dtype=torch.long)
    coefficients = torch.zeros((nodes, width), device=values.device, dtype=values.dtype)
    indices[rows, slots] = cols
    coefficients[rows, slots] = values
    indices = indices.to(h.device)
    coefficients = coefficients.to(h.device)
    pieces = []
    for start in range(0, nodes, 32):
        end = min(start + 32, nodes)
        pieces.append((h[:, indices[start:end], :]
            * coefficients[None, start:end, :, None]).sum(dim=2))
    return torch.cat(pieces, dim=1)


class GeneInteractionGraph(nn.Module):
    """Frozen 2,000-node, 32-channel graph-conditioned expression predictor."""

    def __init__(self, graph):
        super().__init__()
        self.condition = nn.Linear(514, 32)
        self.gene_embedding = nn.Parameter(torch.empty(2000, 32), requires_grad=False)
        self.control_weight = nn.Parameter(torch.empty(32), requires_grad=False)
        self.gate = nn.Linear(514, 32)
        self.self_path = FiveDProjection()
        self.neighbor_path = FiveDProjection()
        self.gene_bias = nn.Parameter(torch.empty(2000), requires_grad=False)
        self.register_buffer('graph', graph)
        self.graph_calls = self.five_axis_calls = 0
        self.requires_grad_(False)

    def forward(self, x):
        if x.ndim != 2 or x.shape[1] != 2514:
            raise ValueError('Frozen 2,000 control genes + 514 condition features required')
        c = x[:, -514:]
        z = F.silu(self.condition(c))
        own = self.self_path(z)
        message = self.neighbor_path(z) * torch.sigmoid(self.gate(c))
        self.five_axis_calls += 2
        h = F.silu(self.gene_embedding[None] + x[:, :-514, None] * self.control_weight)
        neighbor = aggregate(self, h)
        return ((h * own[:, None] + neighbor * message[:, None]).sum(-1)
                / math.sqrt(32) + self.gene_bias)
