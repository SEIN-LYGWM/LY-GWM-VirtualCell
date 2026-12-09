"""Hash-verified fixed-weight inference and development benchmark replay."""
import hashlib
import json
import math
import os
from pathlib import Path, PurePosixPath

import numpy as np

from . import RELEASE_VERSION

SEEDS = (42, 2026, 3407)
REQUIRED_ASSETS = ('assets/config.json', 'assets/graph.npz',
    'assets/reconstruction.npz', *(f'assets/seed-{seed}.npz' for seed in SEEDS))
EXPRESSION_SCALE = 'log1p_CPM_retained_unique_human_genes'
DOSES = (10, 100, 1000, 10000)


def canonical(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True,
        separators=(',', ':'), allow_nan=False).encode('utf-8')


def sha256_file(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _npz(path, expected_keys):
    with np.load(path, allow_pickle=False) as archive:
        _require(set(archive.files) == set(expected_keys), 'Unexpected array keys in ' + path.name)
        arrays = {key: archive[key].copy() for key in archive.files}
    _require(all(not value.dtype.hasobject for value in arrays.values()), 'Object arrays are forbidden')
    return arrays


def parameter_shapes():
    shapes = {'condition.weight': (32, 514), 'condition.bias': (32,),
        'gene_embedding': (2000, 32), 'control_weight': (32,),
        'gate.weight': (32, 514), 'gate.bias': (32,), 'gene_bias': (2000,)}
    for prefix in ('self_path', 'neighbor_path'):
        shapes[prefix + '.bias'] = (32,)
        for k in range(5):
            shapes[f'{prefix}.factors.{k}'] = (2, 2, 2)
    return shapes


class InferenceModel:
    """Load only the named pure-inference assets from a public release folder."""

    def __init__(self, public_root, device='cuda'):
        self.root = Path(public_root).resolve()
        manifest_path = self.root / 'model-manifest.json'
        self.manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
        _require(self.manifest.get('schema') == 'lygwm-inference-release.1', 'Unsupported release schema')
        _require(self.manifest.get('version') == RELEASE_VERSION, 'Unexpected release version')
        _require(self.manifest.get('status') == 'exploratory_development_release', 'Research-preview status required')
        _require(self.manifest.get('seeds') == list(SEEDS), 'Exact three-seed order required')
        assets = self.manifest.get('assets')
        _require(isinstance(assets, dict) and set(REQUIRED_ASSETS) <= set(assets), 'Release assets missing')
        for name, digest in assets.items():
            rel = PurePosixPath(name)
            _require(not rel.is_absolute() and '..' not in rel.parts and '\\' not in name,
                'Asset names must be relative paths')
            _require(isinstance(digest, str) and len(digest) == 64
                and all(c in '0123456789abcdef' for c in digest), 'Malformed asset SHA256')
            path = (self.root / name).resolve()
            _require(path.is_relative_to(self.root) and path.is_file(), 'Asset escapes or is missing from release')
            _require(sha256_file(path) == digest, 'Asset SHA256 mismatch: ' + name)
        self.manifest_sha256 = sha256_file(manifest_path)
        self.config = json.loads((self.root / 'assets/config.json').read_text(encoding='utf-8'))
        genes = self.config.get('gene_ids')
        _require(isinstance(genes, list) and len(genes) == len(set(genes)) == 2000
            and all(isinstance(g, str) for g in genes), 'Exactly 2,000 unique gene IDs required')
        _require(self.config.get('cell_line') == 'A549' and self.config.get('time_hours') == 24
            and self.config.get('expression_scale') == EXPRESSION_SCALE
            and self.config.get('doses_nM') == list(DOSES), 'Frozen input scope differs')
        _require(self.config.get('normalization_gene_count') == 57500, 'Frozen normalization universe differs')
        if 'normalization_gene_ids' in self.config:
            universe = self.config['normalization_gene_ids']
            _require(isinstance(universe, list) and len(universe) == len(set(universe)) == 57500
                and set(genes) <= set(universe), 'Invalid normalization gene order')
        self.genes = genes
        self.x_mean = np.asarray(self.config['x_mean'])
        self.x_std = np.asarray(self.config['x_std'])
        _require(self.x_mean.shape == self.x_std.shape == (2514,)
            and np.isfinite(self.x_mean).all() and np.isfinite(self.x_std).all()
            and (self.x_std > 0).all(), 'Invalid frozen feature scaling')
        reconstruction = _npz(self.root / 'assets/reconstruction.npz', ('mean_treated', 'scale'))
        self.mean_treated = reconstruction['mean_treated']
        scale = reconstruction['scale']
        _require(self.mean_treated.shape == (2000,) and self.mean_treated.dtype in (np.float32, np.float64)
            and np.isfinite(self.mean_treated).all(), 'Invalid treated-mean vector')
        _require(scale.shape == () and np.issubdtype(scale.dtype, np.floating)
            and np.isfinite(scale) and float(scale) > 0, 'Invalid reconstruction scale')
        self.scale = float(scale)
        if 'target_scale' in self.config:
            _require(self.scale == self.config['target_scale'], 'Reconstruction/config scale mismatch')
        graph_arrays = _npz(self.root / 'assets/graph.npz', ('indices', 'values', 'shape'))
        indices, values, shape = (graph_arrays[k] for k in ('indices', 'values', 'shape'))
        _require(indices.dtype == np.int64 and indices.shape == (2, 334992)
            and values.dtype == np.float32 and values.shape == (334992,)
            and shape.dtype == np.int64 and shape.shape == (2,)
            and tuple(shape) == (2000, 2000), 'Frozen graph shape/dtype/count mismatch')
        _require(np.isfinite(values).all() and (values != 0).all()
            and (indices >= 0).all() and (indices < 2000).all(), 'Invalid graph entries')
        linear = indices[0] * 2000 + indices[1]
        _require((linear[1:] > linear[:-1]).all(), 'Graph must have unique coalesced sorted indices')
        os.environ.setdefault('CUBLAS_WORKSPACE_CONFIG', ':4096:8')
        import torch
        from .model import GeneInteractionGraph
        self.device = torch.device(device)
        _require(self.device.type in ('cpu', 'cuda'), 'Only CPU and CUDA are supported')
        if self.device.type == 'cuda':
            _require(torch.cuda.is_available(), 'CUDA unavailable; use --device cpu only on a validated CPU runtime')
        torch.set_num_threads(2)
        torch.use_deterministic_algorithms(True)
        torch.backends.cuda.matmul.allow_tf32 = False
        torch.backends.cudnn.allow_tf32 = False
        graph = torch.sparse_coo_tensor(torch.as_tensor(indices, device=self.device),
            torch.as_tensor(values, device=self.device), (2000, 2000)).coalesce()
        self.models = []
        shapes = parameter_shapes()
        for seed in SEEDS:
            arrays = _npz(self.root / f'assets/seed-{seed}.npz', shapes)
            for key, value in arrays.items():
                _require(value.shape == shapes[key] and value.dtype == np.float32
                    and np.isfinite(value).all(), f'Invalid parameter {seed}:{key}')
            model = GeneInteractionGraph(graph.clone()).to(self.device).eval()
            state = {key: torch.as_tensor(value, device=self.device) for key, value in arrays.items()}
            state['graph'] = graph.clone()
            model.load_state_dict(state, strict=True)
            model.graph = model.graph.coalesce()
            self.models.append(model)
        self.runtime = {'torch': torch.__version__, 'numpy': np.__version__,
            'device': str(self.device), 'mean_treated_dtype': str(self.mean_treated.dtype)}

    def predict_features(self, features, control):
        """Return ensemble delta and seed deltas with the frozen arithmetic order."""
        import torch
        features, control = np.asarray(features), np.asarray(control)
        _require(features.ndim == 2 and features.shape[1] == 2514 and len(features) > 0
            and control.shape == (len(features), 2000)
            and np.isfinite(features).all() and np.isfinite(control).all(),
            'Finite aligned [N,2514] features and [N,2000] controls required')
        x = torch.as_tensor(features, device=self.device, dtype=torch.float32)
        values = []
        with torch.no_grad():
            for model in self.models:
                residual = model(x).cpu().numpy().astype(np.float64)
                values.append(self.mean_treated + residual * self.scale - control)
        result = np.mean(np.stack(values), axis=0)
        _require(np.isfinite(result).all(), 'Nonfinite prediction')
        return result, values

    def normalize_input(self, payload):
        _require(isinstance(payload, dict), 'Input must be a JSON object')
        _require(payload.get('cell_line') == 'A549', 'Only A549 is supported')
        _require(type(payload.get('time_hours')) in (int, float) and payload['time_hours'] == 24,
            'Only numeric 24 hours is supported')
        _require(payload.get('dose_unit') == 'nM' and type(payload.get('dose')) in (int, float)
            and payload['dose'] in DOSES, 'Dose must be 10, 100, 1000 or 10000 nM')
        _require(payload.get('expression_scale') == EXPRESSION_SCALE, 'Expression scale differs')
        genes, values = payload.get('gene_ids'), payload.get('control_log1p_cpm')
        _require(isinstance(genes, list) and len(genes) == 2000
            and all(isinstance(g, str) for g in genes) and len(set(genes)) == 2000
            and set(genes) == set(self.genes), 'Exact 2,000 unique Ensembl IDs required')
        upper = math.log1p(1000002.0)
        _require(isinstance(values, list) and len(values) == 2000
            and all(type(v) in (int, float) and 0 <= v <= upper for v in values),
            'Control expression must contain 2,000 finite nonnegative natural log1pCPM values')
        _require(math.fsum(math.expm1(v) for v in values) <= 1000002.0,
            'Control subset CPM sum exceeds whole-universe total; verify denominator and scale')
        positions = {gene: index for index, gene in enumerate(genes)}
        return np.asarray([values[positions[g]] for g in self.genes], dtype=np.float32)

    def predict(self, payload):
        control = self.normalize_input(payload)
        from rdkit import Chem, DataStructs, rdBase
        from rdkit.Chem import AllChem
        smiles = payload.get('smiles')
        _require(isinstance(smiles, str) and smiles.strip() and len(smiles) <= 10000,
            'A complete valid SMILES is required')
        mol = Chem.MolFromSmiles(smiles)
        _require(mol is not None, 'SMILES could not be parsed')
        smiles = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
        mol = Chem.MolFromSmiles(smiles)
        fingerprint = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=512, useChirality=True)
        molecular = np.zeros(512, dtype=np.float32)
        DataStructs.ConvertToNumpyArray(fingerprint, molecular)
        logdose = np.log10(payload['dose'])
        raw = np.concatenate([control, molecular, [logdose, logdose ** 2]]).astype(np.float32)
        features = ((raw - self.x_mean) / self.x_std).astype(np.float32)[None]
        before = [(m.graph_calls, m.five_axis_calls) for m in self.models]
        delta, _ = self.predict_features(features, control[None])
        calls = [(m.graph_calls - g, m.five_axis_calls - f)
            for m, (g, f) in zip(self.models, before)]
        _require(calls == [(1, 2)] * 3, 'Graph/five-axis execution counters differ')
        metadata = self.metadata()
        metadata.update({'input_sha256': hashlib.sha256(canonical(payload)).hexdigest(),
            'canonical_smiles': smiles, 'dose_nM': payload['dose'],
            'graph_calls': dict(zip(map(str, SEEDS), [g for g, _ in calls])),
            'five_axis_calls': dict(zip(map(str, SEEDS), [f for _, f in calls])),
            'rdkit_version': rdBase.rdkitVersion})
        return {'gene_ids': self.genes, 'control_log1p_cpm': control,
            'predicted_delta': delta[0],
            'predicted_expression': control.astype(np.float64) + delta[0], 'metadata': metadata}

    def metadata(self):
        return {'release_version': RELEASE_VERSION, 'status': 'exploratory_development_release',
            'model_manifest_sha256': self.manifest_sha256,
            'source_binding_sha256': self.manifest.get('source_binding_sha256'),
            'assets': self.manifest['assets'], 'seeds': list(SEEDS),
            'seed_aggregation': 'arithmetic_mean_predictions', 'runtime': self.runtime,
            'scope': {'cell_line': 'A549', 'time_hours': 24, 'gene_count': 2000,
                'expression_scale': EXPRESSION_SCALE},
            'independent_validation_passed': False,
            'limitations': ['Development research prototype; independent validation is incomplete.',
                'Matched-control population RNA endpoint; no continuous trajectory, patient or clinical outcome.',
                'Graph associations do not establish causation; cross-study generalization remains limited.']}


def evaluate_development(prediction, observed, compounds):
    """Frozen development score: gene RMSE per well, then equal compounds."""
    prediction = np.asarray(prediction, dtype=np.float64)
    observed = np.asarray(observed, dtype=np.float64)
    compounds = np.asarray(compounds, dtype=str)
    _require(prediction.shape == observed.shape and observed.ndim == 2
        and observed.shape[1] == 2000 and len(compounds) == len(observed)
        and len(observed) > 0 and np.isfinite(prediction).all()
        and np.isfinite(observed).all(), 'Invalid score arrays')
    errors = np.sqrt(np.mean((prediction - observed) ** 2, axis=1))
    mask = np.abs(observed) >= 0.1
    eligible = mask.sum(axis=1)
    concordant = ((np.sign(prediction) == np.sign(observed)) & mask).sum(axis=1)
    directions = np.full(len(observed), np.nan)
    np.divide(concordant, eligible, out=directions, where=eligible > 0)
    per_compound = {}
    for compound in sorted(set(compounds)):
        keep = compounds == compound
        scores = directions[keep]
        finite = scores[np.isfinite(scores)]
        per_compound[compound] = {'rmse': float(errors[keep].mean()),
            'wells': int(keep.sum()), 'direction': float(finite.mean()) if len(finite) else None,
            'direction_defined_wells': len(finite)}
    auxiliary = [p['direction'] for p in per_compound.values() if p['direction'] is not None]
    return {'rmse': float(np.mean([p['rmse'] for p in per_compound.values()])),
        'direction': float(np.mean(auxiliary)) if auxiliary else None,
        'compounds': len(per_compound), 'wells': len(observed), 'genes': 2000,
        'direction_undefined_wells': int((eligible == 0).sum()),
        'direction_undefined_compounds': len(per_compound) - len(auxiliary),
        'per_compound': per_compound, 'direction_observed_magnitude_threshold': 0.1,
        'metric': 'mean_compound(mean_well(sqrt(mean_gene(squared_error))))',
        'scope': 'development benchmark, not final independent validation'}
