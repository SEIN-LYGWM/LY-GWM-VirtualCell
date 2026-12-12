LY-GWM-VirtualCell: Combining Five-Axis Structured Weights and a Graph World Model for A549 Drug-Response Prediction
====================================================================================================================

**Preprint manuscript V1.2 · 11 December 2026**

Authors: TianLiang Ma, Ting Ma, ZhongYuan Ma

Affiliation: Beijing Miwang Information Technology Co., Ltd., Beijing, China

Correspondence: mtl15739501059@163.com

Website: https://www.sein.wang

中文题目：LY-GWM-VirtualCell：结合五维结构化权重与 Graph World Model 的 A549 药物响应预测模型

Read and download
------------------------------------------------------------------------------

* `Main manuscript (PDF, 19 pages) <LY-GWM-VirtualCell_Manuscript_EN.pdf>`_
* `Supplementary Information (PDF, 8 pages) <Supplementary_Information.pdf>`_
* `Main manuscript with supplement (PDF, 27 pages) <LY-GWM-VirtualCell_Manuscript_with_Supplement.pdf>`_
* `File checksums <SHA256SUMS.txt>`_
* `Version and artifact metadata <metadata.json>`_
* `Paper license: CC BY-NC 4.0 <LICENSE.txt>`_

Abstract
------------------------------------------------------------------------------

Predicting transcriptional responses to chemical interventions offers a concrete task for testing structured virtual-cell models. We present LY-GWM-VirtualCell, an A549 drug-response predictor that combines five-axis structured channel weights with a fixed, training-derived gene co-response graph. The model receives matched vehicle-control expression, compound structure, and dose, and predicts population-average changes in 2,000 genes at an approximately 24-hour endpoint. Each 32-channel transform is a sum of two separable products over five binary input/output axes; the predictor combines gene-specific states, signed neighbor aggregation, and drug-conditioned modulation. We trained on 130 compounds comprising 992 treatment wells and evaluated a fixed three-seed ensemble on 28 compound-held-out development compounds comprising 220 wells. Compound-equal mean well-level RMSE was 0.4051, compared with 0.4032 for the strongest conventional reference in the evaluated project pool and 0.4548 for zero change. Direct reconstruction of post-treatment expression yielded the same RMSE and a descriptive pooled Pearson correlation of 0.8451 across all 440,000 gene–well pairs. Each structured member contains 99,136 learned parameters. Matched dense, identity-graph, and randomized-graph comparisons provide a controlled characterization of the implementation, without establishing a resolved accuracy advantage for either structural component. A standalone inference release reproduces the frozen model's development predictions exactly in the documented A100 environment. The study provides a defined, executable instance of the LingYang Graph World Model research direction for a biological endpoint. Its evidence concerns a repeatedly inspected, same-study development benchmark; independent transfer, continuous temporal simulation, and causal biological interpretation remain separate questions.

Version and reproducibility
------------------------------------------------------------------------------

This repository hosts the V1.2 preprint manuscript. No journal acceptance,
peer-review status, arXiv identifier, or DOI is implied by this GitHub posting.

Paper version 1.2 is an editorial manuscript revision; the underlying model
release remains LYGWM-A54924H-ResearchPreview-0.1.0-dev04051. The reported
benchmark is a same-study, previously inspected development panel of
28 held-out compounds and 220 treatment wells, not an untouched final test.
The primary RMSE averages gene errors within wells, wells within compounds,
and compounds equally. The pooled treated-expression Pearson correlation is
a descriptive statistic, not a percentage accuracy.

The original executable inference snapshot is pinned at commit
``d2839f21063db00f79cc06fd0cdba4182ccce0ea``. Use the repository's existing
`USAGE.txt <../../USAGE.txt>`_ for inference and benchmark commands.
The fixed model, preprocessing, graph, reference outputs, and scoring
implementation are preserved by this documentation release. The paper PDF
provides the methods, architectural comparisons, references, and scope.

The paper's original text and figures use CC BY-NC 4.0; the model and inference
software retain the separate `non-commercial research license <../../LICENSE.txt>`_.
Upstream experimental data retain their own terms.

Suggested citation
------------------------------------------------------------------------------

.. code-block:: bibtex

   @misc{ma2026lygwmvirtualcell,
     author = {Ma, TianLiang and Ma, Ting and Ma, ZhongYuan},
     title = {LY-GWM-VirtualCell: Combining Five-Axis Structured Weights and a Graph World Model for A549 Drug-Response Prediction},
     year = {2026},
     month = {dec},
     note = {Preprint manuscript, version 1.2},
     howpublished = {GitHub},
     url = {https://github.com/SEIN-LYGWM/LY-GWM-VirtualCell/tree/main/paper/v1.2}
   }
