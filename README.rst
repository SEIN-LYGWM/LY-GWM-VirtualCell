LY-GWM VirtualCell｜五维结构化权重＋GraphWorldModel虚拟细胞研究模型
==============================================================================

北京市密网信息科技有限公司 · **0.1.0-dev04051**

LY-GWM VirtualCell由北京市密网信息科技有限公司研发，以团队此前公开的
LY-GWM世界模型研究为架构思想来源之一，借鉴其结构化图表示与干预条件建模
思路，结合五维结构化权重与基因Graph，开展药物干预后的细胞表达响应预测研究。

当前版本面向 **A549细胞系、单药、约24小时** 的群体平均RNA表达变化预测。
研究者输入匹配对照表达、药物结构和支持剂量，即可获得 **2,000个基因** 的
预测变化及带版本信息的结果。

在公开sci-Plex3数据的 **28种开发留出药物、220个处理孔** 上，模型取得
**RMSE 0.4051**。该成绩来自用于模型选择的开发验证。发布推理包已在A100
完成复跑，220个孔的预测与原冻结模型逐项一致。

本项目公开固定权重、独立推理实现、必要预处理与基因图，以及实验数据复跑
和评分工具，支持研究者复现预测、开展研究。自有代码与模型资产仅限非商业
科学研究。

论文 V1.2：摘要与下载
------------------------------------------------------------------------------

**LY-GWM-VirtualCell：结合五维结构化权重与 Graph World Model 的 A549 药物响应预测模型**

TianLiang Ma、Ting Ma、ZhongYuan Ma｜北京市密网信息科技有限公司

论文版本 **V1.2（2026年12月11日）**；配套冻结模型 **0.1.0-dev04051**。
本仓库公开预印本稿、推理代码及固定权重，支持研究者阅读方法并复跑实验。

**摘要（中文概述）**

我们提出 LY-GWM-VirtualCell，将五维结构化通道权重与基于训练数据构建的基因共响应图结合，
用于预测 A549 细胞在单药干预约24小时后的群体平均 RNA 表达变化。模型输入匹配溶媒对照
表达、药物结构和剂量，输出 2,000 个基因的表达变化及重建表达值。每个模型包含
99,136 个学习参数，发布版本采用三个固定模型的预测平均。

在 sci-Plex3 的 130 种药物、992 个处理孔上训练后，冻结模型在 28 种开发留出药物、
220 个处理孔上取得药物等权平均孔级 **RMSE 0.4051**，低于零变化参考的 0.4548，
与所评估常规方法中的最强对照 0.4032 接近。全部 440,000 个基因—实验孔数据对的
给药后预测表达与实测表达的汇总 Pearson 相关系数为 **0.8451**；该相关系数描述表达值
的一致性，包含输入对照背景的贡献，不是准确率百分比。独立推理发布包在所记录的 A100
环境中逐项复现冻结模型的开发集预测。论文提供数学定义、架构对照、真实实验案例和
复现依据，呈现 LingYang Graph World Model 在生物预测任务中的具体实现。
本版证据对应同研究的开发验证，任务范围为约24小时单终点表达响应。

**论文下载**

* `论文正文 PDF（19页） <https://github.com/SEIN-LYGWM/LY-GWM-VirtualCell/raw/refs/heads/main/paper/v1.2/LY-GWM-VirtualCell_Manuscript_EN.pdf>`_
* `补充材料 PDF（8页） <https://github.com/SEIN-LYGWM/LY-GWM-VirtualCell/raw/refs/heads/main/paper/v1.2/Supplementary_Information.pdf>`_
* `正文＋补充合并 PDF（27页，便于完整阅读） <https://github.com/SEIN-LYGWM/LY-GWM-VirtualCell/raw/refs/heads/main/paper/v1.2/LY-GWM-VirtualCell_Manuscript_with_Supplement.pdf>`_
* `英文原摘要、引用与版本说明 <paper/v1.2/README.rst>`_
* `论文文件 SHA256 校验清单 <paper/v1.2/SHA256SUMS.txt>`_

论文正文及原创图表采用 **CC BY-NC 4.0**；推理代码与权重继续采用仓库的非商业科研许可。
论文 V1.2 是文稿修订号，对应既有冻结模型；后续研发迭代与本版论文、权重分别管理。

模型架构与参数
------------------------------------------------------------------------------

模型读取对照细胞表达、药物结构和剂量，通过基因自身信息与关联基因信息的
共同计算，预测给药约24小时后的表达变化。

.. list-table:: 当前冻结版本
   :header-rows: 1
   :widths: 28 72

   * - 项目
     - 当前版本
   * - 输入特征
     - 2,000个基因表达＋512位药物指纹＋2个剂量编码特征，共2,514维
   * - 基因内部表示
     - 每个基因采用32维特征
   * - 基因Graph
     - 2,000个节点、167,496条无向共响应关联边
   * - 五维结构
     - 通道按(2,2,2,2,2)五个轴组织
   * - 结构化变换
     - 两组32→32变换，每组包含两个可分离分量
   * - 条件调制
     - 药物与剂量共同调节自身分支和邻接分支的信息
   * - 单模型学习参数
     - 99,136，约9.91万
   * - 发布集成
     - 三个独立训练、结构相同的固定模型，预测逐基因取平均
   * - 集成学习参数总量
     - 297,408，约29.74万
   * - 输出
     - 2,000个基因的预测表达变化及重建表达值

五维描述权重的组织方式，32维描述基因内部特征的宽度。当前五维变换将32个
通道组织为2×2×2×2×2，并与Graph聚合的信息共同参与预测。参数数量统计
神经网络学习权重；固定基因图、预处理统计和表达重建常量随推理包提供。

快速运行
------------------------------------------------------------------------------

使用Python 3.10或更新版本，在仓库根目录运行：

.. code-block:: console

   python -m pip install -r requirements.txt
   python -m pip install --no-deps .
   python -m lygwm_infer predict --model . --input examples/engineering-input.json --output my-prediction --device cuda

复跑开发集：

.. code-block:: console

   python -m lygwm_infer benchmark --model . --input benchmark/development.npz --output my-benchmark --device cuda --batch-size 32

输出目录须为新目录。参考环境为A100、PyTorch2.0.1+cu117、NumPy1.26.4、
CUDA11.7；其他环境请与参考预测核对。完整输入契约见 `USAGE.txt <USAGE.txt>`_。
支持剂量为10、100、1,000、10,000 nM；表达采用固定基因范围的自然log1pCPM。

结果、许可与思想来源
------------------------------------------------------------------------------

* `模型说明 <MODEL_CARD.txt>`_
* `开发结果复跑记录 <benchmark/replay-report.json>`_
* `非商业科学研究许可 <LICENSE.txt>`_
* `数据来源与上游许可 <DATA_TERMS.txt>`_

架构思想来源之一：Tianliang Ma.
`Why world models fail under intervention: Ontological–causal separation as a necessary structure <https://doi.org/10.21203/rs.3.rs-8377767/v1>`_.
Research Square预印本，2025。

本虚拟细胞版本的配套论文、英文原摘要与引用信息见 `论文 V1.2 <paper/v1.2/README.rst>`_。
