# 耐胃酸/抗胃蛋白酶幽门螺杆菌精准抗菌肽（AI-AMP）从头设计与多目标筛选

> **研究机构**：贝能达医养康研究院（Beinengda Institute of Medicine, Health & Wellness）  
> **课题方向**：方向 C（Direction C）— 胃内严苛微环境适配型抗 *Helicobacter pylori* 精准抗菌肽  
> **阶段状态**：Stage-1（基准核实、胃内约束建模、NSGA-II 多目标进化 Baseline 与云端 GitHub Actions 流水线就绪）

---

## 1. 核心科学目标

传统四联抗生素疗法面临 *H. pylori* 对克拉霉素/甲硝唑耐药率攀升及肠道菌群破坏问题；而天然抗菌肽（AMP）口服进入胃腔后，极易在 **pH 1.5–3.0 强酸** 与 **胃蛋白酶（Pepsin）** 作用下迅速失活。

本项目面向胃腔严苛微环境，构建 **AI-AMP 多目标从头设计与筛选管线**，在 12–25 aa 固相合成（SPPS）低成本短肽空间内，同步优化四大目标：
1. **强抗 *H. pylori* 膜裂解活性潜力**（胃酸 pH 2.0 条件下净电荷 +5 ~ +9，高两亲性 $\alpha$-螺旋疏水矩 $\mu_H$）；
2. **极高胃蛋白酶（Pepsin）耐受度**（精准规避 P1/P1' 为 `F/W/Y/L` 且无 `P` 阻断的易切键，优先以 `I/V/A` 替换维持两亲疏水面）；
3. **极低溶血与胃黏膜细胞毒性**（严格控制 GRAVY、疏水簇与中性 pH 电荷，远离蜂毒肽 Melittin 溶血区）；
4. **肠道益生菌低误伤选择性**（利用组氨酸 `H` 的 $pK_a \approx 6.0$ 实现 **pH 2.0 高电荷激活 $\rightarrow$ pH 7.4 低电荷衰减** 的胃肠 pH 开关，降低对 *Lactobacillus reuteri* 与 *Bifidobacterium* 的误伤）。

---

## 2. 项目结构

```text
hpylori-gastric-amp-design/
├── README.md                                 # 项目总览与快速使用说明
├── RESEARCH_PLAN.md                          # 方向 C 深度研发方案与湿实验闭环设计
├── pyproject.toml                            # 项目元数据与依赖配置（贝能达医养康研究院）
├── configs/
│   └── default.yaml                          # 胃内约束阈值、NSGA-II 参数与白红配色配置
├── data/
│   └── reference_hpylori_amps.json           # 已核实的经典抗 H. pylori AMP 对照集与公开数据源状态
├── src/
│   └── amp/
│       ├── __init__.py
│       ├── features.py                       # pH 2.0/7.4 电荷、Eisenberg μH、GRAVY、Boman、Pepsin 酶切与溶血/益生菌选择性评分
│       └── generator.py                      # Pepsin-Resistant 定向突变引擎 + NSGA-II 多目标 Pareto 优化器
├── scripts/
│   └── run_stage1_cloud.py                   # 云端 Stage-1 全流程（DBAASP 拉取、ML 代理模型、ESM-2 过滤、Top-20 输出、白红学术图与报告）
├── tests/
│   └── test_smoke.py                         # 本地 <5s 轻量单元测试与烟雾测试
└── .github/
    └── workflows/
        └── stage1_cloud_pipeline.yml         # GitHub Actions (ubuntu-latest) 一键云端计算与画图流水线
```

---

## 3. 本地轻量校验（严禁本地重算力）

本地环境仅执行轻量单元测试与特征验证（耗时 < 2 秒）：

```bash
pip install -e ".[dev]"
pytest -v
```

可选本地 `--smoke` 快速验证流水线骨架（仅跑极小种群、不下载 ESM-2）：

```bash
python scripts/run_stage1_cloud.py --smoke
```

---

## 4. 云端全量计算（GitHub Actions）

所有大规模基准库拉取、机器学习活性/溶血模型训练、ESM-2 零样本似然过滤、NSGA-II 进化寻优及 300 DPI 白红学术图表（`#FFFFFF` / `#C8102E`）渲染均托管于 `.github/workflows/stage1_cloud_pipeline.yml`。

在 GitHub 仓库页面点击 **Actions → Stage-1 Gastric AI-AMP Cloud Pipeline → Run workflow** 即可一键生成：
- `results/top20_gastric_amps.csv`
- `results/stage1_metrics.json`
- `results/figures/`（Pareto 前沿图、pH 2.0/7.4 电荷开关图、Pepsin 酶切位点对比图）
- `STAGE1_REPORT.md`

---

© 2026 **贝能达医养康研究院** · Direction C Computational Microbiology & AI-AMP Team
