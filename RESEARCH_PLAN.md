# 方向 C 深度研发方案：耐胃酸/抗胃蛋白酶幽门螺杆菌精准抗菌肽（AI-AMP）从头设计与多目标筛选

**研发单位**：贝能达医养康研究院  
**版本**：Stage-1 Baseline v0.1  
**日期**：2026-12-30  

---

## 1. 战略定位与对比优势

在幽门螺杆菌（*Helicobacter pylori*）创新疗法矩阵中，耐胃酸/抗胃蛋白酶精准抗菌肽（AI-AMP）相对传统抗生素及小分子单靶点抑制剂（如 Urease 脲酶抑制剂、BabA 黏附素抑制剂）具有显著的差异化突破点：

| 维度 | 传统四联抗生素（克拉霉素/甲硝唑/阿莫西林） | 小分子单靶点抑制剂（Urease / BabA） | **方向 C：耐胃酸/抗胃蛋白酶 AI-AMP** |
| :--- | :--- | :--- | :--- |
| **作用机制** | 抑制核糖体/细胞壁/DNA 合成（单分子位点） | 抑制产氨微环境或阻断胃上皮黏附（抑菌/防定植为主） | **物理性膜扰动与微胶束化裂解（Membrane Micellization）**，直接快速杀菌 |
| **耐药突变壁垒** | 低（23S rRNA A2142G/A2143G 等单点突变即耐药） | 中（靶蛋白结合口袋突变或旁路黏附素 SabA/AlpAB 代偿） | **极高**（细菌需重构整个磷脂双分子层电荷结构，连续传代极难产生耐药突变） |
| **对耐药株（MDR）有效性** | 对耐药临床株根除率显著下降（<70%） | 需与杀菌手段联用 | **对敏感株与多重耐药株（CagA+/VacA+）均具同等快速杀菌活性** |
| **肠道微生态影响** | 广谱杀伤，严重破坏肠道菌群并诱发腹泻/菌群失调 | 较温和 | **pH 2.0 激活 / pH 7.4 衰减开关设计**，显著降低对肠道 *L. reuteri* 与 *Bifidobacterium* 误伤 |
| **研发与合成周期** | 新骨架小分子从头合成与成药周期长 | 需高通量筛选、构效优化与多步有机合成 | **12–25 aa 线性短肽固相合成（SPPS）成熟、周期短（1–2 周）、单条纯品合成成本仅数百元人民币** |

---

## 2. 胃腔严苛微环境约束的定量数学建模

天然抗菌肽口服失败的核心瓶颈在于 **胃蛋白酶（Pepsin）水解** 与 **非特异性溶血毒性**。本方案在计算端引入五项硬核理化与酶切约束：

1. **胃酸 pH 2.0 与肠道 pH 7.4 双态净电荷（Henderson–Hasselbalch 精确建模）**：
   - C 端采用酰胺化修饰（`-NH2`，既提升 +1 净电荷又抵御羧肽酶降解）。
   - 在 **pH 2.0** 强酸下，组氨酸（His, $pK_a \approx 6.0$）>99.99% 质子化带 +1 电荷，而 Asp/Glu 质子化呈电中性；进入 **pH 7.4** 肠道后，His 去质子化释放正电荷。
   - **设计目标**：$Q_{\text{pH 2.0}} \in [+5.0, +9.5]$，$Q_{\text{pH 7.4}} \in [+2.0, +6.0]$，且 pH 电荷开关增量 $\Delta Q = Q_{\text{pH 2.0}} - Q_{\text{pH 7.4}} \ge 1.5$。

2. **胃蛋白酶（Pepsin）切割位点精准识别与规避评分**：
   - 依据 ExPASy PeptideCutter 与 Keil 规则，Pepsin 在胃酸（pH 1.3–3.0）下高特异性切割 **P1 或 P1' 为 `F / W / Y / L`** 的肽键；其中相邻双疏水基序 `[FWYL][FWYL]`（如 KR-12 中的 `FL`、TP4 与 HPA3NT3 中的 `LF`）为高敏热切位点（赋予 $1.5\times$ 风险权重）。
   - **脯氨酸（`P`）阻断效应**：当 `P` 位于 P3/P2/P1'/P2' 位时显著抑制 Pepsin 结合（如 Bicarinalin 中 Pro5 对 Trp6 的保护效应）。
   - **定向替换策略**：在保持两亲性 $\alpha$-螺旋疏水面的前提下，优先用 **Pepsin 惰性脂肪族疏水残基 `I / V / A`** 替换 `F / W / Y / L`（如文献对照 SAMP-12aa 将 KR-12 的 `FL` 突变为 `VI`，实现人工胃液 SGF 稳定性的跨越式提升）。

3. **两亲性疏水矩（Eisenberg $\mu_H$, $\delta = 100^\circ$）**：
   - 约束 $\mu_H \in [0.40, 0.72]$，确保抗菌肽在接触 *H. pylori* 带负电外膜（LPS）时折叠为清晰的两亲性 $\alpha$-螺旋。

4. **溶血毒性风险代理（Hemolysis Risk Proxy）**：
   - 综合 GRAVY 疏水性、$\mu_H$ 过载、芳香疏水簇密度与中性 pH 过量正电荷进行量化惩罚，并以高溶血对照蜂毒肽（Melittin）与 HPA3NT3 校准上界，确保候选肽溶血风险分 $\le 0.35$。

5. **肠道益生菌（*L. reuteri* / *Bifidobacterium*）低误伤选择性规则**：
   - 结合 **His 介导的 pH 开关（$\Delta Q$）** 与 **低芳香族（W/F）非特异膜插入倾向**，使多肽在胃黏液酸性微环境高效杀灭革兰氏阴性 *H. pylori*，随胃排空进入中性肠道后静电吸附力大幅衰减，且即使残留极微量被肠胰蛋白酶降解，亦不伤及革兰氏阳性肠道益生菌。

---

## 3. 已核实的经典抗 *H. pylori* 对照集与公开数据源

### 3.1 经典抗 *H. pylori* AMP 对照集（见 `data/reference_hpylori_amps.json`）
- **TP4** (`FIHHIIGGLFSAGKAIHRLIRRRRR`, 25 aa)：MIC 1.5–3.0 µg/mL，富 His 胃酸激活特征突出，但含多个 F/L 易切位点。
- **HPA3NT3** (`FKRLKKLFKKIWNWK-NH2`, 15 aa)：源自 *H. pylori* 核糖体蛋白 L1，强活性但高溶血（250 µM 下 ~69.2% 溶血，由 F1/F8 驱动）。
- **PGLa-AM1** (`GMASKAGSVLGKVAKVALKAAL-NH2`, 22 aa)：MIC ~1.0 µg/mL，天然不含 F/W/Y 芳香残基，极佳低溶血种子骨架。
- **Bicarinalin** (`KIKIPWGKVKDFLVGGMKAV-NH2`, 20 aa)：MIC99 4.8 µg/mL，抗黏附 IC50 < 0.25 µg/mL，与克拉霉素协同，Pro5 提供蛋白酶阻断范例。
- **KR-12** (`KRIVQRIKDFLR-NH2`, 12 aa) 与 **SAMP-12aa** (`KRIVQRIKDVIR-NH2`, 12 aa)：人源 LL-37 最小活性核心及其去 F/L 耐胃液改造体（MIC 8–32 µg/mL，验证了 `FL -> VI` 抗 Pepsin 策略的湿实验可行性）。
- **Temporin-1Ta** (`FLPLIGRVLSGIL-NH2`, 13 aa) 与 **Melittin** (`GIGAVLKVLTTGLPALISWIKRKRQQ-NH2`, 26 aa)：分别作为低电荷边界对照与高溶血负对照。

### 3.2 公开 AMP 数据源接口核实
- **DBAASP v3 REST API** (`https://dbaasp.org/peptides`)：已实测 **HTTP 200 JSON 实时可用**，云端流水线可直接分页拉取带 MIC 与溶血标注的多肽样本。
- **APD3** (`https://aps.unmc.edu/downloads`)：已实测 **HTTP 200**，支持按物种直接下载 FASTA 基准库。
- **DRAMP** (`http://dramp.cpu-bioinfor.org/downloads/`)：直连 curl 返回 403（WAF 校验），云端脚本支持从 Figshare 镜像或本地上传缓存读取。
- **CAMP** (`https://camp.bicnirrh.res.in/`)：Web 端 HTTP 200 可访问，可作为非 AMP 阴性样本补充来源。

---

## 4. 计算-湿实验低成本闭环（Stage-1 $\rightarrow$ Stage-2）

```text
[Stage-1 云端计算 (GitHub Actions)]
  DBAASP/Reference 基准库 -> 随机森林活性/溶血代理模型 + ESM-2 零样本似然过滤
  -> Pepsin-Resistant 定向突变 + NSGA-II 多目标寻优 -> Top-20 耐胃酸精准 AMP 候选序列
            │
            ▼ （低成本固相合成 SPPS：12–20 aa，纯度 >95%，预算可控）
[Stage-2 湿实验快速验证闭环]
  1. 人工胃液稳定性测试（SGF, pH 2.0 + Pepsin 37°C 孵育 1h/2h/4h，RP-HPLC 测定残留完整率）
  2. 抗 H. pylori 标准株（ATCC 43504 / SS1）及耐药临床株微量肉汤稀释法 MIC/MBC（pH 5.5 & pH 7.0）
  3. 益生菌选择性面板（L. reuteri & Bifidobacterium spp. MIC，计算选择性指数 SI = MIC_probiotic / MIC_Hp）
  4. 人红细胞溶血率（HC50）与人胃黏膜上皮细胞 GES-1 细胞毒性（CC50）
            │
            ▼ （将实测 MIC / SGF 半衰期 / 溶血数据回灌代理模型，迭代 Stage-3 主动学习）
```

---

## 5. 下一步里程碑
- **Stage-1.5（云端首跑）**：将本仓库推送至 GitHub 并触发 `stage1_cloud_pipeline.yml`，获得首版 Top-20 候选肽与 `STAGE1_REPORT.md`。
- **Stage-2（结构复核与湿实验立项）**：对 Top-20 进行 AlphaFold2/ESMFold 螺旋构象复核与全原子胃酸分子动力学（可选），优选 Top-8 进入固相合成与 SGF/MIC/溶血湿实验验证。
