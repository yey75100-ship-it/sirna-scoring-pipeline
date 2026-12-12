# RRM2 siRNA 理性设计初筛流程

这个文件夹包含一个可重复运行的 Python 流程：从 NCBI 下载人和小鼠 RRM2 RefSeq mRNA，再从人源 mRNA 逐位生成 19 nt siRNA 靶位点，评估人鼠保守性、设计特征和种子区风险，并导出表格与高清图。

## 快速运行（Windows）

第一次运行前，在本文件夹打开 PowerShell：

    py -3.13 -m venv .venv
    .\.venv\Scripts\python.exe -m pip install -r requirements.txt
    .\.venv\Scripts\python.exe run_analysis.py

如果电脑没有 Python 3.13，可把第一条命令的 3.13 改为已安装的 Python 3 版本。流程使用 Biopython 读取 FASTA，requests 访问 NCBI，pandas 写表，matplotlib/seaborn 作图。

主流程会联网访问 NCBI E-utilities。每次默认重新查询最新可用的 RefSeq 记录；结果会把实际选到的登录号、版本、转录本全名、nt 长度和选择依据写进 sequence_summary.txt 与 sequence_metadata.json，并在终端打印。NCBI 记录以后可能更新，因此复现时应同时保留这份摘要、FASTA 和运行日期。

RRM2 分析还会下载人源主参考转录本的 GenBank 注释文件（当前为 `NM_001034.4.gb`），读取其中 CDS 特征坐标；另行下载人源 transcript variant 1（当前为 `NM_001165931.1`）用于核对候选是否同时覆盖两个转录本。

## 换成其他靶基因

通常只需打开 run_analysis.py，修改文件顶部的这一行，然后重新运行：

    GENE_SYMBOL = "RRM2"

流程会按人类基因符号检索，并把小鼠符号自动转为首字母大写形式（例如 RRM2 → Rrm2）。若目标基因的小鼠官方符号不符合这个大小写规律，可在紧邻的 MOUSE_GENE_SYMBOL 参数中填写小鼠符号；留空时不需要改它。更换靶基因后请核对终端打印的基因名称、登录号和转录本。

## 脚本说明

- run_analysis.py：唯一的主流程脚本。通过 NCBI Gene 和 Nucleotide E-utilities 找到精确物种对应的基因，再从关联的 NM_ RefSeq mRNA 记录中优先选择 MANE Select；另获取人源 transcript variant 1 与主转录本 GenBank 注释。程序把 CDS 坐标映射到每个 19 nt 窗口，标注 5′UTR/CDS/3′UTR、起始密码子后前 75 nt 避让状态和双亚型覆盖情况，再评分、筛榜、写表和绘图。
- run_blast_check.py：独立的短序列 BLASTn 脱靶初筛。默认读取 `top10_cds_conserved.csv` 的前 5 条 guide，合并为一次查询，在 NCBI RefSeq RNA 数据库请求人类分类筛选，并在结果中再次只保留 Homo sapiens、排除 RRM2 命中。脚本遵守 NCBI 的请求间隔与 RID 轮询限速，含 HTTP 超时和总运行时限，写出 `blast_top5_summary.csv`。BLAST 是脱靶初筛，不等于实验结论。

主流程可使用本地已有的 FASTA 离线重算：

    .\.venv\Scripts\python.exe run_analysis.py --offline

离线模式读取 human_target.fasta、mouse_target.fasta、human_variant1.fasta、sequence_metadata.json 及相应 GenBank 注释文件；这些文件需先由联网主流程下载齐全。离线模式不会重新访问 NCBI。

## 设计逻辑（初筛，不是实验结论）

每一个 19 nt 窗口以 1 nt 步长移动。sense 链与目标 mRNA 同序列，输出为 RNA 字母（U）；guide 链严格反向互补，方向均为 5′→3′。两条 CSV 中的链序列都是 19 nt 本体，不含悬垂；常见订购形式可在各链 3′ 端加 dTdT，也可采用 UU，具体按实验体系和供应商格式确认。

硬筛依次保留：仅含 A/C/G/T 的窗口、GC 30%–52%、没有连续 4 个及以上相同碱基、sense 或 guide 均没有 UGUGU / GUCCUUCAA 基序。发夹/自互补用 19 nt 序列上的简单 Watson–Crick 配对茎长度估算，在综合得分中扣分，不宣称它是 RNAfold 或热力学自由能计算。

综合分数为一个可解释的排序启发式：GC 适中度 30%、guide 两端 AU 组成差 25%、Reynolds 8 条特征通过比例 20%、Ui-Tei Class Ia 4 条特征通过比例 15%、简化发夹分 10%；连续重复或指定免疫刺激基序另有扣分。经典规则启发来自 Reynolds 等 2004 年论文与 Ui-Tei 等 2004 年论文。这里的分数没有用本靶基因的实验结果训练，不能预测真实敲低率。

区域注释以 GenBank CDS 特征的 1-based inclusive 坐标为准；19 nt 窗口只有在完整落于 CDS 内时才标为 CDS，跨越边界的窗口会标成跨区。`avoids_start_codon_after_first_75nt` 表示该窗口没有与 CDS 起始后 75 nt（从起始密码子第一个碱基算起）重叠。`covers_both_isoforms` 表示完整 19 nt sense 序列能在 transcript variant 1 中精确找到。

两份 CDS 精简榜先要求通过原有硬筛、处于 CDS 且同时覆盖两个人源亚型，再按综合分由高到低选择；入选窗口的起始位点至少相隔 25 nt。保守榜优先使用人鼠零错配候选；不足 10 条时，才可用人鼠仅 1 个 guide 非种子区错配（guide 第 1 位或第 9–19 位）的候选补足，并在 `conserved_selection_basis` 与错配位置列中注明。

热力学不对称分是 guide 第 1–4 位和第 16–19 位 AU 比例差换算到 0–100 的序列代理量；它不是最近邻模型计算的 ΔG。Ui-Tei 部分按 guide 5′端 A/U、sense 5′端 G/C、guide 前 7 nt 中至少 5 个 A/U、没有超过 9 nt 的连续 GC 段计分。Reynolds 部分包含 GC 范围、sense 末端 AU、同碱基重复，以及 sense 第 3、10、13、19 位偏好。

小鼠保守性是将每条人源 19 nt sense 序列与小鼠 mRNA 中每个 19 nt 窗口逐一比较，报告最少错配数；不允许插入或缺失。种子区是 guide 第 2–8 位。其 GC 比例只用于低/中/高提示，不等于真实 off-target 预测。要判断潜在转录本命中，可在主流程完成后再单独运行：

    .\.venv\Scripts\python.exe run_blast_check.py

BLAST 结果用于人工复核完整 guide 的相似匹配；seed-mediated off-target 仍需全转录组 seed 位点分析、实验验证和适当的阴性对照。

## 主要输出

- human_target.fasta、mouse_target.fasta：本次下载的 mRNA 序列。
- human_variant1.fasta、NM_001034.4.gb：人源 variant 1 序列和主参考转录本 GenBank 注释；文件名会随 RefSeq 登录号变化。
- sequence_summary.txt、sequence_metadata.json：基因 ID、RefSeq 登录号、转录本标题、长度、选择依据和下载记录。
- all_candidates.csv：全部 19 nt 窗口、链序列、保守性、规则特征、种子区与评分明细。
- top20_sirna.csv：硬筛通过者中排序最高的 20 条；若硬筛候选不足 20 条，会用其余候选补足并在 primary_filters_pass 列注明。
- top10_cds_human.csv：人源 CDS、双亚型覆盖、硬筛通过并按起始位置去重叠的 Top 10。
- top10_cds_conserved.csv：在上述条件基础上的人鼠完全保守 Top 10；若不足 10 条，会按说明启用最多 1 个非种子区错配候选补位。
- filtering_funnel.png：筛选数量漏斗图，300 dpi。
- score_distribution.png：GC 含量与综合得分散点图；用颜色区分 CDS、UTR 与跨区窗口，星号标出最终人鼠保守 CDS 榜前 5 条，300 dpi。
- pipeline_summary.json：阈值、候选数及评分组成摘要。
- blast_top5_summary.csv：运行 BLAST 脚本后生成的前 5 条非 RRM2 人源 RefSeq RNA 命中摘要，包括最长连续完全匹配碱基数、总完全匹配碱基数、命中基因、登录号和覆盖度。

## 规则参考

- NCBI Entrez E-utilities：<https://www.ncbi.nlm.nih.gov/books/NBK25497/>
- Reynolds A. et al. Rational siRNA design for RNA interference. Nature Biotechnology (2004), PMID 14758366：<https://pubmed.ncbi.nlm.nih.gov/14758366/>
- Ui-Tei K. et al. Guidelines for the selection of highly effective siRNA sequences for mammalian and chick RNA interference. Nucleic Acids Research (2004)：<https://doi.org/10.1093/nar/gkh247>
- NCBI BLAST API 与使用限制：<https://blast.ncbi.nlm.nih.gov/doc/blast-help/developerinfo.html>

本工具仅用于研究设计的计算初筛。19 nt 完整 guide BLAST 不能穷尽 seed-mediated off-target；候选还需结合细胞类型、转录本表达、化学修饰、递送方式和实验对照进行选择与验证。
