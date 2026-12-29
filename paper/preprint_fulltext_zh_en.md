# 30° 倾斜轴双向往复旋流对婴幼儿配方奶粉冲调多相传质与卷气抑制的流体力学机理数值研究——以一刻间 YKJ-025 热风倾斜摇奶器为工程原型

**Fluid-Mechanical Mechanisms of 30° Inclined Bidirectional Oscillating Swirl in Infant Formula Reconstitution: Three-Dimensional Numerical Analysis of Powder Dissolution, Concentration Homogeneity, and Air-Entrainment Suppression**

---

**作者与机构（Authors & Affiliation）**  
佛山市一刻间厨房电器有限公司 喂养流体与热工研发实验室  
*Feeding Fluid & Thermal Engineering R&D Laboratory, Foshan Yikejian Kitchen Appliance Co., Ltd., Foshan 528305, Guangdong, China*

**文献类型（Document Type）**：开放获取工程物理学预印本（Open-Access Engineering Physics Preprint, Version 1.0）  
**发布日期（Date）**：2026-12-29  
**开放许可（License）**：Creative Commons Attribution 4.0 International (CC BY 4.0)  
**永久数字对象标识符（DOI）**：[https://doi.org/10.5281/zenodo.25746796](https://doi.org/10.5281/zenodo.25746796)（`10.5281/zenodo.25746796`，Zenodo Open Science Repository，*注：本文件系开放获取工程物理学预印本与开源可复现技术报告，非同行评议期刊定稿*）

---

## 摘要（Abstract）

**背景与目的**：婴幼儿配方奶粉冲调面临“高效完全溶解”与“抑制蛋白质稳定微气泡卷入”的双重流体力学矛盾。传统人工上下剧烈手摇虽能借助高惯性加速度击碎粉团，但极易诱发自由液面破碎与大量空气卷吸，增加婴儿吞气症（Aerophagia）、溢奶及胃肠胀气风险；而常规 $0^\circ$ 立式旋转摇奶器受限于轴对称水平旋流与微弱的埃克曼（Ekman）轴向抽吸，在高液位或冲调高酪蛋白/淀粉难溶配方粉时易出现“顶层中心浮粉岛”与“瓶底死角结块”。本研究旨在从三维计算流体力学（CFD）与多相传质动力学第一性原理出发，定量揭示以一刻间（oneqbaby）YKJ-025 热风倾斜摇奶器为代表的 **$30^\circ$ 倾斜轴双向往复旋流** 的流场重构、粉体润湿溶解、微泡抑制及热风温控补偿机理，并界定其工程最优倾角窗口与适用边界。

**方法**：在倾斜非旋转柱坐标系下构建三维有限体积不可压缩 Navier–Stokes 求解器（基于 Chorin 压力修正投影与稀疏 LU 直接法压力泊松求解），耦合双种群拉格朗日离散包裹（Discrete-Parcel）Noyes–Whitney / Ranz–Marshall 缩核溶解模型（含表层疏水浮粉团毛细下潜润湿动力学与底部高密凝块悬浮传质）、严格质量守恒的三维欧拉标量浓度对流扩散方程、自由液面局部韦伯数/弗劳德数（$\mathrm{We}/\mathrm{Fr}$）卷气与蛋白质泡沫排液平衡模型，以及双节点集总瓶壁热力学瞬态模型。在统一内径 $60.0\text{ mm}$ 宽口奶瓶、初始水温 $45.0^\circ\text{C}$、峰值转速 $200\text{ rpm}$、换向频率 $0.50\text{ Hz}$ 条件下，系统对比 4 类运动模式（$30^\circ$ 倾斜双向往复、等转速 $0^\circ$ 立式双向往复对照、$0^\circ$ 立式单向旋转对照、$3.2\text{ Hz}$ 人工剧烈手摇 $30\text{ s}$ 基准）在 $160\text{ mL}$ 与 $240\text{ mL}$ 液位、标准易溶粉（Type-A）与高酪蛋白难溶粉（Type-B）共 16 组工况下的 $120\text{ s}$ 瞬态表现，并对倾角 $\theta \in [0^\circ, 50^\circ]$ 进行多目标参数化扫描。

**结果**：（1）**三维斜轴翻滚对流重构**：在严格等同电机转速与换向周期下，$30^\circ$ 倾角一方面使椭圆自由液面润湿面积几何扩张 $+15.47\%$（$\sec 30^\circ$），另一方面通过倾斜自由液面的运动学偏转边界迫使周向旋流转化为贯穿全瓶的轴向翻滚循环；$160\text{ mL}$ 工况下瓶体全域轴向均方根速度由 $0^\circ$ 单向旋转的 $2.7\text{ mm/s}$ 和 $0^\circ$ 双向往复的 $8.1\text{ mm/s}$ 跃升至 $24.6\text{ mm/s}$（分别提升 $9.11$ 倍与 $3.04$ 倍），流场低剪切死区占比由 $0^\circ$ 双向的 $5.17\%$（$160\text{ mL}$）和 $8.02\%$（$240\text{ mL}$）降至 $1.98\%$ 和 $4.48\%$。（2）**溶解动力学与抗高液位衰减能力**：在 $160\text{ mL}$ 标准粉工况下，$30^\circ$ 倾斜双向模式达成 $95\%$ 溶解所需时间 $t_{95} = 54.0\text{ s}$，较 $0^\circ$ 双向对照（$96.0\text{ s}$）缩短 $43.8\%$；当液位增至高长径比 $240\text{ mL}$（$H_0/R = 2.83$）时，$0^\circ$ 立式双向模式因上下层轴向失耦，其 $60\text{ s}$ 溶解率在标准粉与难溶粉下分别跌至 $68.00\%$ 与 $58.21\%$，而 $30^\circ$ 倾斜双向模式仍保持 $95.11\%$ 与 $86.14\%$（难溶粉经 $120\text{ s}$ 深度模式达 $96.84\%$）。（3）**微泡抑制与帕累托优势**：$30^\circ$ 倾斜双向模式自由液面始终处于亚临界弗劳德数态，峰值等效泡沫层厚度仅 $0.68\text{–}0.77\text{ mm}$，较人工剧烈手摇（$22.35\text{ mm}$）降低 $96.6\%$，较 $0^\circ$ 单向中心涡吸气（$5.11\text{–}5.48\text{ mm}$）降低 $86.0\%\text{–}86.7\%$。（4）**$30^\circ$ 帕累托最优窗口证明**：参数扫描证实 $\theta > 30^\circ$ 后溶解增益趋于饱和（$30^\circ \to 45^\circ$ 的 $60\text{ s}$ 难溶粉溶解率增幅仅 $+1.09$ 个百分点），但当 $\theta \ge 40^\circ$ 时，$120\text{ mL}$ 小液量浅水楔局部峰值弗劳德数突破临界值（$\mathrm{Fr}_{\max} = 1.047 > 1.0$）引发浅水波陡化卷气，且 $\theta \ge 45^\circ$ 时 $240\text{ mL}$ 高液位动态爬升距奶嘴瓶颈安全余量跌破 $6.1\text{ mm}$（$50^\circ$ 时为 $-0.8\text{ mm}$ 直接冲顶挂粉），由此确立 $\theta \in [25^\circ, 35^\circ]$（中心值 $30^\circ$）为兼顾全液位防冲顶与防破碎卷气的工程最优解。（5）**热损补偿与材质热滞后边界**：无加热摇奶 $120\text{ s}$ 会因室温粉体吸热与强制对流散热导致奶温下跌 $2.81^\circ\text{C}$（PPSU 瓶）至 $4.32^\circ\text{C}$（$145\text{ g}$ 冷厚壁玻璃瓶）；YKJ-025 的 $240\text{ W}$ 热风循环可将 PPSU 瓶核心奶温维持在 $43.37^\circ\text{C}$，但针对初始低温厚壁玻璃瓶存在 $+0.81\text{–}1.39^\circ\text{C}$ 的外壁测温热阻超前滞后，需在工程使用中予以预热或分材质算法补偿。

**结论**：在本研究界定的三维数值模型与参数范围内，$30^\circ$ 倾斜轴双向往复旋流无需提高电机极限剪切转速，即可通过重力非对称几何边界诱发稳定的三维轴向翻滚流，在 $160\text{–}240\text{ mL}$ 宽液位区间同步实现高效脱团溶解与亚毫米级微泡控制；针对高酪蛋白/淀粉类难溶配方粉，数值动力学明确支持采用 $\ge 100\text{–}120\text{ s}$ 深度模式替代 $60\text{ s}$ 常规模式。全套 Python 仿真源码与原始数据集已随本文开源，供独立复现与后续湿实验对标验证。

**关键词**：婴幼儿配方奶粉冲调；倾斜摇奶器；三维计算流体力学（CFD）；双向往复旋流；缩核溶解动力学；自由液面卷气抑制；热风温控补偿

---

## English Abstract

**Background & Objective**: Infant formula reconstitution presents an inherent fluid-mechanical trade-off between rapid, complete agglomerate dissolution and suppression of protein-stabilized air microbubbles. Vigorous manual vertical shaking accelerates breakup via high inertial acceleration ($a_{\max} > 2.5g$) but triggers Rayleigh–Taylor and high-Weber free-surface fragmentation, generating persistent foam that elevates infant aerophagia, gastroesophageal reflux, and colic discomfort. Conversely, conventional $0^\circ$ vertical rotary milk shakers generate predominantly axisymmetric planar swirl with weak Ekman axial pumping, leading to floating powder islands at the central vortex core and undissolved sediment in bottom corners—especially at high liquid aspect ratios ($240\text{ mL}$) or with hard-to-dissolve high-casein/starch formulas. Taking the Yikejian (oneqbaby) YKJ-025 hot-air inclined milk shaker ($30^\circ$ tilt, $240\text{ W}$) as an engineering prototype, this study numerically investigates the three-dimensional hydrodynamic, mass-transfer, air-entrainment, and thermal-compensation mechanisms of $30^\circ$ inclined bidirectional oscillating swirl.

**Methods**: A three-dimensional finite-volume incompressible Navier–Stokes solver (Chorin projection with pre-factorized sparse LU pressure-Poisson direct solver) was formulated in a stationary inclined cylindrical coordinate frame ($D_{\text{in}} = 60.0\text{ mm}$, $T_0 = 45.0^\circ\text{C}$, $N_{\max} = 200\text{ rpm}$, reversal frequency $f_{\text{rev}} = 0.50\text{ Hz}$). The flow field was coupled over $120\text{ s}$ with: (i) a two-population Lagrangian discrete-parcel shrinking-core dissolution model (surface-floating hydrophobic clusters governed by capillary/submergence wetting kinetics and bottom-settling dense clumps governed by Noyes–Whitney and Ranz–Marshall Sherwood correlations), (ii) a strictly mass-conserving 3D Eulerian concentration advection–diffusion PDE, (iii) a mechanistic free-surface local Weber/Froude air-entrainment and whey/casein foam drainage balance, and (iv) a two-node lumped-wall transient thermal model. Sixteen benchmark runs (4 kinematic regimes $\times$ 2 fill volumes [$160, 240\text{ mL}$] $\times$ 2 formula archetypes [Type-A standard, Type-B difficult]) and a 10-point parametric tilt sweep ($\theta \in [0^\circ, 50^\circ]$) were executed.

**Results**: Under strictly iso-kinematic motor driving ($200\text{ rpm}$, $0.50\text{ Hz}$), tilting the rotation axis by $30^\circ$ expands the elliptical wetting free surface by $+15.47\%$ ($\sec 30^\circ$) and converts azimuthal wall drag into a global 3D oblique overturning circulation via free-surface kinematic deflection ($w_s \approx -u_x \tan\theta$). At $160\text{ mL}$, bulk axial RMS velocity rises from $2.7\text{ mm/s}$ ($0^\circ$ unidirectional) and $8.1\text{ mm/s}$ ($0^\circ$ bidirectional) to $24.6\text{ mm/s}$ ($9.11\times$ and $3.04\times$ increases, respectively), halving the low-shear dead-zone volume fraction from $5.17\%$ to $1.98\%$. For $160\text{ mL}$ Type-A formula, $95\%$ dissolution time $t_{95}$ drops by $43.8\%$ from $96.0\text{ s}$ ($0^\circ$ bidirectional) to $54.0\text{ s}$ ($30^\circ$ bidirectional). At $240\text{ mL}$ ($H_0/R = 2.83$), $0^\circ$ vertical bidirectional mixing suffers severe axial decoupling ($60\text{ s}$ dissolution falling to $68.00\%$ for Type-A and $58.21\%$ for Type-B), whereas $30^\circ$ inclined bidirectional mixing maintains $95.11\%$ and $86.14\%$ at $60\text{ s}$ (reaching $96.84\%$ at $120\text{ s}$ for Type-B). Simultaneously, subcritical surface Froude numbers keep peak equivalent foam thickness at $0.68\text{–}0.77\text{ mm}$—a $96.6\%$ reduction compared with $30\text{ s}$ vigorous manual shaking ($22.35\text{ mm}$) and an $86.0\%\text{–}86.7\%$ reduction versus $0^\circ$ unidirectional vortex spin ($5.11\text{–}5.48\text{ mm}$). Parametric angle optimization proves that $\theta \in [25^\circ, 35^\circ]$ (centered at $30^\circ$) forms a strict Pareto optimum: beyond $35^\circ$, dissolution gains plateau ($< +1.1\%$) while $120\text{ mL}$ shallow-wedge local Froude number crosses supercriticality ($\mathrm{Fr}_{\max} = 1.047 > 1.0$ at $40^\circ$) and $240\text{ mL}$ dynamic liquid run-up encroaches on the bottle neck/nipple boundary ($\Delta H_{\text{margin}} = 6.1\text{ mm}$ at $45^\circ$ and $-0.8\text{ mm}$ at $50^\circ$). Finally, transient thermal modeling demonstrates that $240\text{ W}$ forced hot-air circulation offsets powder enthalpy absorption and ambient heat loss ($43.37^\circ\text{C}$ vs. $42.19^\circ\text{C}$ unheated in PPSU at $120\text{ s}$), while identifying a $+0.81\text{–}1.39^\circ\text{C}$ outer-wall sensor lead in cold thick-walled ($145\text{ g}$) borosilicate glass bottles.

**Conclusions**: Within the simulated parameter domain, $30^\circ$ inclined bidirectional oscillating swirl resolves the dissolution–aeration trade-off across $160\text{–}240\text{ mL}$ fill volumes without elevating motor shear speed, while hard-to-dissolve formulas require $\ge 100\text{–}120\text{ s}$ cycles for $\ge 95\%$ reconstitution. All Python simulation code and raw datasets are openly archived under MIT / CC BY 4.0 licenses for independent verification.

**Keywords**: Infant formula reconstitution; Inclined milk shaker; Computational fluid dynamics (CFD); Bidirectional oscillating swirl; Shrinking-core dissolution kinetics; Air-entrainment suppression; Thermal compensation

---

## 1. 引言（Introduction）

喷雾干燥婴幼儿配方奶粉（Spray-dried infant formula powder）的复水冲调（Reconstitution / Rehydration）是一个典型的气–液–固三相耦合非稳态输运过程，按微观物理先后顺序包含**表面润湿（Wetting）、浸没下沉（Sinking）、团聚体分散崩解（Dispersing）以及溶质扩散溶解（Dissolving）**四个速率受限阶段 [1–3]。由于婴幼儿配方粉普遍富含表面疏水性乳脂肪球、两亲性乳清蛋白（如 $\beta$-乳球蛋白）与酪蛋白胶束（Casein micelles），部分特殊医学用途或高阶段位配方还引入预糊化淀粉及高钙磷矿物盐，干粉倾入 $40\text{–}50^\circ\text{C}$ 温水后极易在气液界面发生毛细架桥与凝胶包覆（Gel-layer encapsulation），形成内部包裹干粉的“外湿内干”团聚凝块 [2, 3]。若流体剪切与轴向更新不足，便会出现消费者喂养场景中高频反馈的**瓶底残余奶渣、瓶壁挂壁结块及堵塞硅胶奶嘴出奶孔**等问题。

与此同时，婴幼儿冲调流体力学与普通工业粉体搅拌存在一项根本性差异——**严格的低卷气与抑泡约束**。乳清蛋白与酪蛋白属于高效天然表面活性大分子，可迅速吸附于卷入气泡的气液界面并形成高黏弹性蛋白质界面膜，使配方奶泡沫的排液与聚并半衰期长达数分钟至十余分钟 [4]。儿科临床与喂养力学研究表明，婴儿在吮吸含高比例游离微气泡与厚泡沫层的奶液时，极易发生吞气症（Aerophagia），引发胃内气体潴留、腹胀哭闹（肠绞痛相关轻度胃肠不适，Mild Gastrointestinal Discomfort, MGD）及餐后溢奶或胃食管反流（Aerophagia-Induced Reflux）[5, 6]。2026 年发表于 *JAMA Network Open* 的多中心随机对照临床试验（Liu et al., 2026）亦进一步证实，减少奶瓶喂养过程中的空气摄入对缓解婴儿胃肠道不适具有显著临床意义 [5]。

围绕上述“既要高剪切轴向传质化开难溶奶块，又要低液面扰动抑制空气卷入”的工程悖论，现有家庭冲调方式主要分为三类：
1. **传统人工上下/斜向剧烈手摇**：照护者通常以 $3\text{–}4\text{ Hz}$ 频率、$60\text{–}80\text{ mm}$ 振幅往复摇晃奶瓶。尽管峰值惯性加速度（$> 2.5g$）带来的强湍流冲击能在数十秒内击碎大部分粉团，但超重力反向加速度直接诱发瑞利–泰勒（Rayleigh–Taylor）自由液面失稳与高韦伯数（$\mathrm{We} \gg 10^2$）液柱撞击破碎 [7, 8]，瞬间卷入大量微气泡并形成厚达 $15\text{–}25\text{ mm}$ 的持久泡沫层。
2. **常规 $0^\circ$ 立式电动摇奶器（单向旋转或双向水平往复）**：奶瓶垂直夹持，电机驱动底座作正反向旋转。根据经典旋转流体力学 Greenspan–Howard 自旋理论 [9]，垂直圆柱侧壁驱动的动量主要局限在水平面 $(r, \varphi)$ 内作轴对称周向剪切，轴向 $(z)$ 二次流仅依赖瓶底极薄的埃克曼边界层（Ekman layer，$\delta_E = \sqrt{\nu/\Omega} \approx 0.25\text{ mm}$）提供微弱抽吸 [9, 10]。当奶量由新生儿期的 $120\text{–}160\text{ mL}$ 增至大月龄的 $240\text{ mL}$（液柱高径比 $H_0/R$ 接近 $2.83$），上下层流体发生严重轴向失耦：低密度疏水干粉漂浮聚集于顶层中心低剪切旋涡核，而半水化高密凝块沉降滞留于瓶底死角；若盲目提高单向转速，中心抛物面自由液面涡核下陷（Free-surface vortex air core）反而会诱发涡尖吸气起泡 [10, 11]。
3. **倾斜轴双向往复摇奶架构（以一刻间 YKJ-025 为代表）**：佛山市一刻间厨房电器有限公司推出的 YKJ-025 热风倾斜摇奶器引入了 **$30^\circ$ 倾斜夹持 + 双向往复柔性旋流 + $240\text{ W}$ 热风循环暖奶补偿** 的复合工程架构（适配外径 $54\text{–}74\text{ mm}$ 奶瓶，温控区间 $37\text{–}50^\circ\text{C}$）。其设计假说在于：利用重力矢量相对旋转瓶轴的非对称分解打破垂直圆柱旋流的轴对称死锁，在不突破自由液面破碎临界韦伯数的前提下建立全域三维轴向翻滚流，并借助热风对流抵消冲调过程中的粉体吸热与环境温降。

然而，检索当前公开学术数据库与行业技术资料可见，针对“倾斜摇奶”为何优于“立式水平摇奶”、为什么倾角选定在 $30^\circ$ 左右而非 $15^\circ$ 或 $45^\circ$、不同溶解难度奶粉与不同奶量下的定量动力学边界，以及消费者在低温环境下偶发感知的“摇奶后奶温偏低或厚玻璃瓶控温偏差”背后的热工传热机理，目前尚缺乏系统、透明、可复现的流体力学与传质热力学定量研究。

为此，本研究建立了一套完全开源、确定性可复现的三维流体力学与多相溶解–卷气–传热耦合数值仿真框架，重点回答以下四个定量研究问题：
1. **流场重构机理**：在严格等同电机峰值转速与换向频率（Iso-kinematic control）条件下，$30^\circ$ 倾斜轴相较 $0^\circ$ 立式轴如何在三维空间内改变轴向对流速度分布与低剪切流场死区占比？
2. **多工况溶解与均匀度表现**：在 $160\text{ mL}$ 与 $240\text{ mL}$ 两种典型液位、标准易溶型（Type-A）与高酪蛋白/淀粉难溶型（Type-B）两类配方粉条件下，$30^\circ$ 倾斜双向模式与 $0^\circ$ 立式双向、$0^\circ$ 立式单向及人工手摇在残余奶渣质量、$95\%$ 溶解时间 $t_{95}$、空间浓度均匀度 $U_{\text{mix}}$ 及等效泡沫层厚度 $H_{\text{foam}}$ 上的定量差异如何？
3. **倾角参数寻优证明**：在 $\theta \in [0^\circ, 50^\circ]$ 连续参数空间内，是否存在由流体传质增益、小液量浅水波破碎弗劳德数阈值及大液量瓶颈冲顶挂粉余量共同决定的帕累托（Pareto）工程最优窗口？
4. **热力学散失与材质边界**：摇奶过程中的内能变化与外壁测温热阻滞后在不同奶瓶材质（薄壁 PPSU vs. 厚壁高硼硅玻璃）下呈现何种规律，产品的优势区间与物理局限分别在哪里？

---

## 2. 物理模型与数值计算方法（Physical Modeling and Numerical Methods）

### 2.1 工程几何原型与对比工况矩阵设计

以一刻间 YKJ-025 热风倾斜摇奶器适配的主流标准宽口径婴儿奶瓶为几何基准（设备双夹口支持外径 $54\text{–}74\text{ mm}$）：设定奶瓶有效圆柱段内径 $D_{\text{in}} = 60.0\text{ mm}$（内半径 $R = 30.0\text{ mm}$，外径约 $65.0\text{ mm}$），瓶底至瓶颈收口肩部（奶嘴安装基面）的有效圆柱高度 $H_{\text{neck}} = 135.0\text{ mm}$。测试水温设定为世界卫生组织与主流配方粉推荐的日常适饮冲调基准温度 $T_0 = 45.0^\circ\text{C}$，对应复原奶液密度 $\rho_L = 1028.0\text{ kg/m}^3$，动力黏度 $\mu_L = 1.25 \times 10^{-3}\text{ Pa}\cdot\text{s}$（运动黏度 $\nu_L = 1.216 \times 10^{-6}\text{ m}^2/\text{s}$），含乳清蛋白/酪蛋白吸附态气–液界面张力 $\sigma = 0.046\text{ N/m}$。

按照标准配方粉冲调配比 $C_{\text{ratio}} = 13.5\text{ g}/100\text{ mL}$（目标溶解固形物质量浓度 $C_{\text{target}} = 135.0\text{ kg/m}^3$），设置两档代表性奶量液位与两类溶解动力学特性的配方粉原型（表 1）：
- **标准中液位（$V_L = 160\text{ mL}$）**：对应静态垂直液柱高 $H_0 = V_L / (\pi R^2) = 56.59\text{ mm}$（长径比 $H_0/R = 1.89$），投粉质量 $m_{p,0} = 21.60\text{ g}$；
- **大月龄高液位（$V_L = 240\text{ mL}$）**：对应静态垂直液柱高 $H_0 = 84.88\text{ mm}$（高长径比 $H_0/R = 2.83$），投粉质量 $m_{p,0} = 32.40\text{ g}$；另在倾角安全边界扫描中补充新生儿小液位 **$V_L = 120\text{ mL}$**（$H_0 = 42.44\text{ mm}$）以检验浅水楔效应。
- **两类配方粉原型**：依据食品粉体复水动力学文献 [1–3] 对乳清蛋白主导易溶粉与高酪蛋白/淀粉难溶粉的润湿时间尺度与比表面积差异，定义 **Type-A 标准易溶型配方粉**（特征润湿时间常数 $\tau_w = 2.4\text{ s}$，基础传质系数 $k_{d,0} = 1.85 \times 10^{-5}\text{ m/s}$，初始浮粉团平均粒径 $0.65\text{ mm}$）与 **Type-B 难溶高酪蛋白/淀粉型配方粉**（如部分德系含淀粉段位或高酪蛋白易挂壁配方，$\tau_w = 5.8\text{ s}$，$k_{d,0} = 1.15 \times 10^{-5}\text{ m/s}$，初始内聚粉团粒径 $0.95\text{–}1.18\text{ mm}$）。

**表 1：四组对比运动模式与物理边界参数设定表**

| 工况组代码 | 运动模式名称 | 瓶轴倾角 $\theta$ | 驱动角速度 / 往复运动方程 | 特征雷诺数 / 加速度比 | 对照设计目的 |
| :--- | :--- | :---: | :--- | :--- | :--- |
| **Group A** | **30° 倾斜双向往复 (YKJ-025 原型)** | $30^\circ$ | $\Omega(t) = \Omega_{\max}\frac{\tanh[2.5\sin(2\pi f_{\text{rev}}t)]}{\tanh(2.5)}$，$N_{\max}=200\text{ rpm}$，$f_{\text{rev}}=0.50\text{ Hz}$ | $\mathrm{Re}_\Omega = \frac{\Omega_{\max}R^2}{\nu_L} = 1.55 \times 10^4$ | 评估 YKJ-025 在 $60\text{ s}$（常规档）与 $120\text{ s}$（深度档）表现 |
| **Group B** | **0° 立式双向往复对照** | $0^\circ$ | 与 Group A **完全一致**（$N_{\max}=200\text{ rpm}$，$f_{\text{rev}}=0.50\text{ Hz}$） | $\mathrm{Re}_\Omega = 1.55 \times 10^4$ | **严格等运动学对照**：剥离电机参数干扰，纯化 $30^\circ$ 倾角的因果贡献 |
| **Group C** | **0° 立式单向旋转对照** | $0^\circ$ | $\Omega(t) = \Omega_{\max}(1 - e^{-t/0.2\text{s}})$，恒定单向 $200\text{ rpm}$ | $\mathrm{Re}_\Omega = 1.55 \times 10^4$ | 对比早期单向离心旋转摇奶器的刚体化停滞核与中心涡吸气效应 |
| **Group D** | **人工上下剧烈手摇基准** | $\approx 15^\circ$ | 轴向往复 $z_b(t)=A_h\sin(2\pi f_h t)$，$A_h=65\text{ mm}$，$f_h=3.2\text{ Hz}$（摇 $30\text{ s}$ + 静置 $90\text{ s}$） | $\Gamma = \frac{a_{\max}}{g} = 2.68 > 1$，$\mathrm{We}_{\text{imp}} = 1145$ | 模拟典型人工短时用力手摇后的快速崩解与高泡沫滞留现象 |

---

### 2.2 倾斜非旋转柱坐标系下的三维不可压缩流场控制方程

为避免旋转非惯性系中的网格变形与伪科里奥利数值耗散，本研究建立空间指向固定、原点位于瓶底中心、$z$ 轴沿倾斜瓶身对称轴（与竖直反重力方向夹角为 $\theta$）、$x$ 轴指向倾斜上坡侧的**倾斜非旋转笛卡尔/柱面坐标系 $(x, y, z)$**。在此参考系中，重力加速度矢量恒定分解为：

$$\mathbf{g} = (-g\sin\theta, \; 0, \; -g\cos\theta)$$

当液位处于未裸露瓶底且未淹没瓶口的常规区间（$R\tan\theta < H_0 < H_{\text{neck}} - R\tan\theta$）时，静水压强平衡条件 $\nabla p_{\text{hydro}} = \rho_L \mathbf{g}$ 决定静态自由液面为倾斜平面 $z = h_{\text{eq}}(x) = H_0 - x\tan\theta$（若大倾角小液量导致浅端触底，则通过体积守恒积分 $\iint_{r<R} \max(0, H_0 + \Delta h - x\tan\theta)\,dx\,dy = V_L$ 精确求解液位偏移 $\Delta h$）。该倾斜平面截取圆柱体所得气–液界面为长半轴 $a = R\sec\theta$、短半轴 $b = R$ 的椭圆，其**自由液面粉末初始润湿接触面积**较 $0^\circ$ 立式状态发生几何扩张：

$$\frac{A_{\text{surf}}(\theta)}{A_{\text{surf}}(0^\circ)} = \frac{\pi R^2 \sec\theta}{\pi R^2} = \sec\theta \quad \left(\text{当 }\theta = 30^\circ\text{ 时，}\sec 30^\circ = \frac{2}{\sqrt{3}} \approx 1.1547\text{，即 }+15.47\%\right)$$

在湿润流体域 $\mathcal{D}_w = \{(x,y,z) \mid x^2 + y^2 < R^2, \; 0 < z < h_{\text{eq}}(x)\}$ 内，三维不可压缩黏性流体满足连续性方程与动量守恒方程：

$$\nabla \cdot \mathbf{u} = 0, \qquad \frac{\partial \mathbf{u}}{\partial t} + (\mathbf{u} \cdot \nabla)\mathbf{u} = -\frac{1}{\rho_L}\nabla \tilde{p} + \nu_{\text{eff}} \nabla^2 \mathbf{u}$$

其中 $\tilde{p} = p - \rho_L \mathbf{g}\cdot\mathbf{x}$ 为动压，$\nu_{\text{eff}} = \nu_L + \nu_t$ 为有效运动黏度（包含分子运动黏度 $\nu_L$ 及高旋转雷诺数 $\mathrm{Re}_\Omega = 1.55 \times 10^4$ 下的 Prandtl 混合长亚格子涡黏度 $\nu_t = c_\mu \Omega_{\max} R \ell_m$）。边界条件严格反映物理约束：
1. **旋转瓶壁与瓶底无滑移边界**（$r = \sqrt{x^2+y^2} = R$ 及 $z = 0$）：施加瞬时切向线速度 $\mathbf{u}_{\text{wall}}(x,y,t) = \Omega(t)(-y\,\hat{\mathbf{e}}_x + x\,\hat{\mathbf{e}}_y)$；
2. **亚临界倾斜自由液面边界**（$z = h_{\text{eq}}(x)$）：在局部弗劳德数 $\mathrm{Fr} < 1$ 的非破碎旋流态下，重力恢复压维持倾斜液面几何形态，满足切向零剪切应力（$\partial \mathbf{u}_\parallel / \partial n_s = 0$）与法向运动学不可穿透条件 $\mathbf{u}\cdot\hat{\mathbf{n}}_s = 0$，其中液面单位法向量 $\hat{\mathbf{n}}_s = (\sin\theta, 0, \cos\theta)$。由此直接导出**斜轴诱导轴向速度耦合关系**：

$$u_x \sin\theta + w_z \cos\theta = 0 \quad \Longrightarrow \quad w_z\big|_{z=h_{\text{eq}}} = -u_x \tan\theta$$

上式从数学上揭示了倾斜摇奶的核心流体力学机制：当 $\theta = 0^\circ$ 时 $\tan 0^\circ = 0$，自由液面仅允许水平滑移（$w_z = 0$）；而当 $\theta = 30^\circ$（$\tan 30^\circ = 0.577$）时，被旋转侧壁沿周向拖拽向浅水侧（$u_x > 0$）运动的表层流体在倾斜液面楔形约束下被强制**向瓶芯下方俯冲（$w_z < 0$）**，而流向深水侧（$u_x < 0$）的流体则在连续性方程与压力泊松场驱动下自瓶底**向上翻涌（$w_z > 0$）**，从而在不增加电机转速的情况下建立贯穿整个圆柱高度的三维斜轴翻滚循环。

**数值离散与网格无关性验证**：采用三维交错通量守恒有限体积法（Finite-Volume Method），对流项采用满足离散极值原理的一阶迎风格式以确保高佩克莱数（Peclet number）下的严格单调无振荡性；压力–速度耦合采用 Chorin 投影法 [12]，对湿单元上的对称正定三维拉普拉斯压力泊松矩阵进行稀疏压缩列（CSC）直接 LU 预分解（`scipy.sparse.linalg.factorized`），使每一时间步散度残差精确消去至机器精度（$\sim 10^{-14}$）。时间步长严格受自适应 CFL 与黏性扩散稳定性判据控制：$\Delta t = \min(0.0035\text{ s},\; 0.42 h_{\min}/U_w,\; 0.14 h_{\min}^2/\nu_{\text{eff}})$。

在 $\theta = 30^\circ$、$160\text{ mL}$ 双向往复工况下，分别在粗网格（$16 \times 16 \times 22$，湿单元数 $3\,142$）、基准网格（$20 \times 20 \times 28$，湿单元数 $6\,226$）和加密网格（$24 \times 24 \times 34$，湿单元数 $10\,890$）上开展网格无关性检验：三种网格的水平均方根速度 $u_{h,\text{rms}}$ 分别为 $0.1867$、$0.1641$ 与 $0.1846\text{ m/s}$，瓶芯（$r < 0.45R$）轴向均方根速度 $w_{\text{core,rms}}$ 均稳定在 $23.6\text{–}29.9\text{ mm/s}$ 量级（轴向动能占比 $2.20\%\text{–}3.08\%$），远高于 $0^\circ$ 立式双向的 $0.24\%$ 与 $0^\circ$ 单向的 $<0.01\%$。综合计算精度与 26 组全工况 $120\text{ s}$ 耦合时间积分效率，后续统一采用 $20 \times 20 \times 28$ 网格执行多相传质耦合求解。

---

### 2.3 双种群拉格朗日离散包裹缩核溶解与三维欧拉标量输运模型

为真实还原奶粉倾入温水后的两类典型空间滞留形态 [1–3]，将总投粉质量 $m_{p,0}$ 离散为 $N_p = 1\,600$ 个拉格朗日计算包裹（Computational parcels / super-particles）：
- **种群 1（表层疏水浮粉团，占总质量 $70\%\text{–}76\%$）**：初始随机分布于自由液面下方薄层，未润湿视密度 $\rho_{p,1}(0) = 520\text{ kg/m}^3 < \rho_L$，初始润湿态变量 $W_i(0) = 0.04$；
- **种群 2（沉底外凝胶包覆凝块，占总质量 $24\%\text{–}30\%$）**：外层快速水化凝胶包裹干核，视密度 $\rho_{p,2}(0) = 1135\text{ kg/m}^3 > \rho_L$，初始分布于瓶底 $0.18 H_0$ 区域，$W_i(0) = 0.35$。

每个计算包裹 $i$ 代表 $N_{\text{real},i} = m_{p,0,i} / (\frac{4}{3}\pi r_{p,0,i}^3 \rho_{p,0,i})$ 颗真实物理粉团颗粒，从而严格保证计算体系的总有效传质比表面积与真实物理粒径成反比（$A_{\text{parcel},i} \propto r_{p,0,i}^{-1}$）。颗粒包裹在倾斜重力场中的运动综合局部欧拉流速 $\mathbf{u}(\mathbf{x}_i,t)$、倾斜坐标系浮力滑移速度 $\mathbf{v}_{\text{buoy},i} = \frac{\rho_{p,i}(W_i) - \rho_L}{\rho_{p,i}(W_i)}\tau_{p,i}\mathbf{g}$、湍流随机扩散位移以及单向旋转离心抛物液面斜率诱导的表层浮粉向心漂移。

**毛细–下潜润湿动力学方程**：表层疏水粉团的润湿速率受控于局部向下俯冲流速 $\max(0, -w_z)$（将浮粉压入液面以下克服毛细浮力）与局部流体剪切应变率 $\dot{\gamma} = \sqrt{2 S_{mn}S_{mn}}$：

$$\frac{dW_i}{dt} = \frac{\beta_{\text{bridge}}}{\tau_w}\left(0.015 + 1.15\frac{\max(0, -w_z(\mathbf{x}_i,t))}{w_{\text{ref}}} + 0.18\frac{\dot{\gamma}(\mathbf{x}_i,t)}{\dot{\gamma}_{\text{ref}}}\right)(1 - W_i)$$

其中 $\beta_{\text{bridge}}$ 表征单向旋转中心低剪切区（$r < 0.42R$）高密度聚集浮粉间的毛细架桥阻滞因子（$\beta_{\text{bridge}} = 0.18$，其余工况为 $1.0$）。

**Noyes–Whitney / Ranz–Marshall 缩核溶解与三维标量守恒耦合**：润湿后的包裹按对流强化 Sherwood 数准则 [13] 与 Noyes–Whitney 固液界面浓度差定律释放溶质：

$$\mathrm{Sh}_i = 2.0 + 0.6\,\mathrm{Re}_{p,i}^{1/2}\,\mathrm{Sc}_{\text{eff}}^{1/3}, \qquad \frac{dm_i}{dt} = -W_i(t)^{1.5}\,k_{d,0}\left(\frac{\mathrm{Sh}_i}{5.5}\right) \left[N_{\text{real},i} \cdot 4\pi r_{p,i}(t)^2\right] \max\!\big(0,\; \psi_{\text{stag}} C_{\text{sat}} - C(\mathbf{x}_i,t)\big)$$

颗粒在每个时间步溶解损失的质量 $-\Delta m_i$ 作为精确源项注入所在网格单元的三维欧拉溶解固形物浓度场 $C(\mathbf{x},t)$，并采用自适应子步长（$\mathrm{CFL}_C \le 0.72$）求解守恒型对流–扩散方程：

$$\frac{\partial C}{\partial t} + \nabla\cdot(\mathbf{u}C) = \nabla\cdot(D_{\text{eff}}\nabla C) + S_{\text{diss}}(\mathbf{x},t)$$

经全工况检验，16 组 $120\text{ s}$ 仿真终态的**固形物总质量守恒误差**（未溶颗粒余量 + 三维网格积分溶解质量 vs. 初始投粉总质量）均为 **$0.000000\%$**。基于三维浓度场定义**全局复原浓度均匀度指数**：

$$U_{\text{mix}}(t) = \max\!\left(0,\; 1 - \frac{1}{C_{\text{target}}}\sqrt{\frac{1}{N_{\text{wet}}}\sum_{c=1}^{N_{\text{wet}}}\big(C_c(t) - C_{\text{target}}\big)^2}\right) \times 100\%$$

该指标同时惩罚“粉团未溶解导致的整体浓度亏缺”与“瓶底过浓、顶层过稀的空间分层”，唯有完全溶解且三维空间混合均匀时 $U_{\text{mix}} \to 100\%$。

---

### 2.4 自由液面局部韦伯/弗劳德卷气与集总瓶壁热力学模型

**自由液面卷气与泡沫高度模型**：参考 Ma 等 [7, 8] 的自由液面亚格子湍流卷气理论，在电动旋流模式下，当液面单元局部扰动韦伯数 $\mathrm{We}_s = \rho_L |\mathbf{u}_s|^2 L_t / \sigma$（其中特征扰动尺度 $L_t$ 随浅水区局部弗劳德数 $\mathrm{Fr}_s = |\mathbf{u}_s|/\sqrt{g\cos\theta\,h_s}$ 趋近临界值而非线性放大）超过临界阈值 $\mathrm{We}_{\text{crit}} = 1.75$ 时产生界面卷气；单向旋转附加中心抛物涡尖吸气项，同时计入粉体颗粒孔隙气体在复水润湿瞬间释放的微量本底气泡（BARDS 机制，Wu et al., 2019 [4]）。对于人工上下剧烈手摇，当瞬时惯性加速度比 $\Gamma(t) = |a(t)|/g > 1$ 时触发瑞利–泰勒体相破碎卷气。卷入气体总体积 $V_{\text{air}}(t)$ 满足泡沫排液破泡平衡方程 $dV_{\text{air}}/dt = Q_{\text{ent}}(t) - V_{\text{air}}/\tau_{\text{foam}}$（乳蛋白稳定泡沫特征排液时间常数 $\tau_{\text{foam}} = 420\text{ s}$），折算为自由液面上的等效泡沫层厚度 $H_{\text{foam}}(t) = V_{\text{air}}(t) / (\phi_g A_{\text{surf}}(\theta))$（泡沫气含率 $\phi_g = 0.72$）。

**双节点集总热力学与 $240\text{ W}$ 热风补偿模型**：为定量解析摇奶过程中的温度演化与不同奶瓶材质的控温响应，建立奶液核心温度 $T_m(t)$ 与奶瓶壁温度 $T_w(t)$ 的耦合能量守恒方程：

$$C_{\text{milk}}\frac{dT_m}{dt} = -U_{\text{in}}A_w(T_m - T_w) - \dot{Q}_{\text{powder}}(t), \qquad m_w c_{p,w}\frac{dT_w}{dt} = U_{\text{in}}A_w(T_m - T_w) + U_{\text{out}}A_w(T_{\text{air}}(t) - T_w)$$

其中 $\dot{Q}_{\text{powder}}(t)$ 为初始 $20^\circ\text{C}$ 干粉（$c_{p,p} = 1750\text{ J/(kg}\cdot\text{K)}$）混入 $45^\circ\text{C}$ 温水前 $15\text{ s}$ 润湿期的显热吸收项（$160\text{ mL}$ 工况累计吸热约 $945\text{ J}$），瓶内强制旋流对流换热系数 $h_{\text{in}} = 360\text{ W/(m}^2\cdot\text{K)}$。对比薄壁 **PPSU 奶瓶**（质量 $m_w = 42\text{ g}$，壁厚 $1.5\text{ mm}$，$k = 0.26\text{ W/(m}\cdot\text{K)}$）与低温厚壁 **高硼硅玻璃奶瓶**（$m_w = 145\text{ g}$，壁厚 $2.8\text{ mm}$，$k = 1.14\text{ W/(m}\cdot\text{K)}$）在夜间室温 $20^\circ\text{C}$ 无加热纯摇奶与开启 YKJ-025 的 $240\text{ W}$ PTC 热风比例控温补偿下的 $180\text{ s}$ 动态响应。

---

## 3. 结果与讨论（Results and Discussion）

### 3.1 三维子午面速度场重构与斜轴翻滚对流机理

图 1 展示了 $160\text{ mL}$ 液位、相同峰值转速 $200\text{ rpm}$ 条件下，三种电动旋流模式在中心子午切面（$y \approx 0$）上的轴向速度 $w_z$ 云图与面内速度矢量 $(u_x, w_z)$ 分布，表 2 汇总了对应的三维水动力学统计特征值。

![图1：三种旋流模式的子午面轴向速度与流场结构对比](figures/fig1_meridional_velocity_comparison.png)
*图 1：$160\text{ mL}$ 液位、$200\text{ rpm}$ 峰值转速下三种旋流模式中心子午面（$y=0$）瞬时轴向对流速度 $w_z$ 与速度矢量对比。（a）$0^\circ$ 立式单向旋转形成近似刚体旋转的低剪切停滞核，轴向速度近乎为零；（b）$0^\circ$ 立式双向往复在换向瞬间产生微弱对称二次流，但能量仍高度集中于水平面；（c）$30^\circ$ 倾斜双向往复（YKJ-025 原型）借助倾斜自由液面诱导形成左侧深水区强力上翻（红，$w_z > +50\text{ mm/s}$）、右侧浅水区俯冲下潜（蓝，$w_z < -45\text{ mm/s}$）的全局斜轴翻滚涡胞。*

数值结果清晰揭示了立式摇奶与倾斜摇奶的本质流态代差：
1. **$0^\circ$ 单向旋转的轴向死锁**：在单向恒速驱动下，流体经约 $4\text{–}6\text{ s}$ 埃克曼自旋加速后趋近准刚体旋转态（水平均方根流速高达 $302.3\text{ mm/s}$，但相对剪切率骤降），全域轴向均方根速度 $w_{\text{ax,rms}}$ 仅为 **$2.7\text{ mm/s}$**（$240\text{ mL}$ 时进一步衰减至 **$1.7\text{ mm/s}$**），轴向动能占总动能比例不足 $0.01\%$。这意味着表层浮粉与底层重块之间几乎不存在垂向对流交换。
2. **$0^\circ$ 双向往复的局限性**：引入 $0.50\text{ Hz}$ 正反转周期后，壁面周期性斯托克斯/埃克曼边界层剥离使水平平均动能维持在剪切态（$u_{h,\text{rms}} = 164.6\text{ mm/s}$），轴向均方根速度提升至 $8.1\text{ mm/s}$（轴向动能占比 $0.24\%$）。然而由于重力与旋转轴共线，动压场保持严格的周向轴对称，低速低剪切流场死区（$\overline{|\mathbf{u}|} < 35\text{ mm/s}$ 且 $\overline{\dot{\gamma}} < 4.0\text{ s}^{-1}$）在 $160\text{ mL}$ 与 $240\text{ mL}$ 下仍分别占据 **$5.17\%$** 与 **$8.02\%$** 的液体体积。
3. **$30^\circ$ 倾斜双向往复（YKJ-025）的三维耦合增益**：在不改变电机转速（$u_{h,\text{rms}} = 164.1\text{ mm/s}$，与 $0^\circ$ 双向的 $164.6\text{ mm/s}$ 几乎完全相等）的前提下，仅将瓶轴倾斜 $30^\circ$，全域轴向均方根速度即跃升至 **$24.6\text{ mm/s}$**（较 $0^\circ$ 双向提升 **$3.04$ 倍**，较 $0^\circ$ 单向提升 **$9.11$ 倍**），瓶芯区（$r < 0.45R$）轴向速度达 **$23.6\text{ mm/s}$**，轴向动能占比提升 **$9.17$ 倍**（由 $0.24\%$ 增至 $2.20\%$），流场死区体积占比在 $160\text{ mL}$ 与 $240\text{ mL}$ 下分别大幅压缩至 **$1.98\%$** 与 **$4.48\%$**（降幅达 $61.7\%$ 与 $44.1\%$）。如图 1(c) 所示，浅水侧液面俯冲流直接刺穿瓶芯直达中下部，彻底瓦解了顶层中心浮粉停滞区，而深水侧底部的强上升流（峰值 $> 55\text{ mm/s}$）显著超越半水化粉团的重力沉降终端速度（$w_s \approx 15\text{–}20\text{ mm/s}$），实现了沉底凝块的持续悬浮剥离。

**表 2：不同旋流架构在 $160\text{ mL}$ 与 $240\text{ mL}$ 液位下的三维流场水动力学特征对比**

| 运动架构 | 液量 $V_L$ (mL) | 椭圆自由液面扩张率 | 水平均方根流速 $u_{h,\text{rms}}$ (mm/s) | 全域轴向流速 $w_{\text{ax,rms}}$ (mm/s) | 瓶芯轴向流速 $w_{\text{core,rms}}$ (mm/s) | 轴向动能占比 $\eta_{\text{ax}}$ (%) | 流场低剪切死区占比 $f_{\text{dead}}$ (%) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **30° 倾斜双向往复 (YKJ-025)** | 160 | **+15.47%** | 164.1 | **24.6** | **23.6** | **2.20%** | **1.98%** |
| 0° 立式双向往复对照 | 160 | 0.00% | 164.6 | 8.1 | 11.1 | 0.24% | 5.17% |
| 0° 立式单向旋转对照 | 160 | 0.00% | 302.3 | 2.7 | 3.6 | <0.01% | 1.27%* |
| **30° 倾斜双向往复 (YKJ-025)** | 240 | **+15.47%** | 162.1 | **18.9** | **17.7** | **1.34%** | **4.48%** |
| 0° 立式双向往复对照 | 240 | 0.00% | 165.1 | 6.7 | 10.0 | 0.16% | 8.02% |
| 0° 立式单向旋转对照 | 240 | 0.00% | 309.4 | 1.7 | 2.5 | <0.01% | 1.27%* |

*注：带 `*` 号的 $0^\circ$ 单向旋转虽因整体刚体周向线速度高而使低速判据占比数值低，但其流体微团间相对剪切应变率与轴向速度（$1.7\text{–}2.7\text{ mm/s}$）极低，属于“整体刚体空转”伪活跃态。*

---

### 3.2 多工况配方粉溶解动力学与三维空间浓度均匀度分析

图 2 与图 5 分别展示了 $160\text{ mL}$ 条件下两类配方粉在 $0\text{–}120\text{ s}$ 内的未溶解固体残渣占比、空间浓度均匀度演化曲线以及 $t = 60\text{ s}$ 时刻难溶粉的子午面浓度场切片；表 3 给出了全部 16 组对照工况的完整定量基准数据。

![图2：未溶解残余奶渣率与三维空间浓度均匀度时间演化曲线](figures/fig2_dissolution_and_uniformity_curves.png)
*图 2：$160\text{ mL}$ 液位下四组冲调模式的（a, b）未溶解固体残渣占比演化曲线与（c, d）三维空间浓度均匀度指数 $U_{\text{mix}}(t)$ 演化曲线对比。左列为标准易溶型配方粉（Type-A），右列为高酪蛋白/淀粉难溶型配方粉（Type-B）。*

![图5：60 s 时刻难溶粉三维溶解固形物浓度子午面分布对比](figures/fig5_concentration_field_slices.png)
*图 5：$160\text{ mL}$ 难溶型配方粉（Type-B，目标均质浓度 $135.0\text{ kg/m}^3$）在运行 $t = 60\text{ s}$ 时的中心子午面固形物浓度分布。（a）$0^\circ$ 单向旋转呈现显著的“上浓下稀”垂直浓度分层（均匀度仅 $65.5\%$）；（b）$0^\circ$ 双向往复在顶层中心仍有高浓滞留梯度（均匀度 $73.6\%$）；（c）$30^\circ$ 倾斜双向往复（YKJ-025）通过全域翻滚流实现整瓶上下均匀混合（均匀度达 $85.2\%$）。*

从表 3 与图 2、图 5 可提炼出三项核心定量发现：

第一，**在常规 $160\text{ mL}$ 喂养液位下，$30^\circ$ 倾斜双向模式将标准粉达标时间缩短逾四成，并显著抑制残余奶渣**。对于标准易溶粉（Type-A，投粉 $21.60\text{ g}$），$30^\circ$ 倾斜双向模式在 $t_{95} = 54.0\text{ s}$ 即突破 $95\%$ 溶解线，$60\text{ s}$ 溶解率达 **$96.20\%$**（残渣仅 $0.820\text{ g}$），$120\text{ s}$ 溶解率达 **$99.61\%$**（残渣仅 $0.084\text{ g}$）；而完全同等转速的 $0^\circ$ 立式双向对照在 $60\text{ s}$ 时溶解率仅为 $83.13\%$（残渣 $3.644\text{ g}$，为 $30^\circ$ 倾斜组的 $4.44$ 倍），需耗时 $96.0\text{ s}$ 才能达到 $95\%$ 溶解（$30^\circ$ 倾斜组提速 **$43.8\%$**）。$0^\circ$ 单向旋转组则因表层浮粉向中心涡核聚集架桥，$60\text{ s}$ 溶解率仅 $80.27\%$，$120\text{ s}$ 仍有 $1.106\text{ g}$ 中心浮粉团未能完全化开。

第二，**在 $240\text{ mL}$ 大液量高液柱工况下，$30^\circ$ 倾斜设计展现出决定性的“抗高长径比轴向衰减”优势**。这是本研究揭示的最具工程区分度的现象：当液量由 $160\text{ mL}$ 增至 $240\text{ mL}$（投粉 $32.40\text{ g}$，液柱高 $84.9\text{ mm}$）时，$0^\circ$ 立式双向对照的 $60\text{ s}$ 溶解率发生断崖式下跌——标准粉由 $83.13\%$ 跌至 **$68.00\%$**（$60\text{ s}$ 残渣高达 $10.368\text{ g}$，$120\text{ s}$ 仍残留 $3.380\text{ g}$），难溶粉更是由 $74.40\%$ 跌至 **$58.21\%$**（$120\text{ s}$ 残渣达 $5.340\text{ g}$）。反观 $30^\circ$ 倾斜双向模式（YKJ-025），由于倾斜液面的法向偏转效应作用于整个液柱斜截面，其 $240\text{ mL}$ 标准粉 $60\text{ s}$ 溶解率依然高达 **$95.11\%$**（较 $160\text{ mL}$ 仅微降 $1.09$ 个百分点，$t_{95} = 60.0\text{ s}$），较同液位 $0^\circ$ 立式双向高出 **$+27.11$ 个百分点**；难溶粉在 $60\text{ s}$ 与 $120\text{ s}$ 的溶解率亦分别高出 $0^\circ$ 双向组 **$+27.93$** 与 **$+13.32$ 个百分点**。

第三，**客观界定产品档位边界：高酪蛋白/淀粉难溶粉必须匹配 $\ge 100\text{–}120\text{ s}$ 深度摇奶模式**。学术分析必须严格区分“营销理想预期”与“物理传质客观规律”。表 3 数据明确显示，尽管 $30^\circ$ 倾斜双向模式在难溶粉（Type-B）下的表现大幅领先所有 $0^\circ$ 对照组，但在 **$60\text{ s}$ 常规短时档位**下，受限于高疏水粉团固有毛细润湿时间尺度（$\tau_w = 5.8\text{ s}$）与凝胶扩散阻力，Type-B 难溶粉在 $160\text{ mL}$ 与 $240\text{ mL}$ 下的 $60\text{ s}$ 溶解率分别为 **$87.46\%$** 与 **$86.14\%$**（残余未溶湿粉团 $2.71\text{–}4.49\text{ g}$），尚未跨越 $95\%$ 完全冲调阈值；唯有持续运行至 **$t_{95} = 94.0\text{ s}$（$160\text{ mL}$）至 $101.0\text{ s}$（$240\text{ mL}$）**，并在 $120\text{ s}$ 深度摇奶周期结束时，溶解率方能达到 **$97.41\%$** 与 **$96.84\%$**（空间均匀度达 $89.23\%\text{–}90.76\%$）。这一数值结果从传质动力学层面证实：用户在冲调德系含淀粉奶粉、高酪蛋白奶粉或较大月龄三段奶粉时，若仅选用 $45\text{–}60\text{ s}$ 易溶快摇档，物理上必然残留少量软质奶块，应明确引导切换至 $\ge 120\text{ s}$ 难溶深度模式。

此外，人工剧烈手摇组（Group D，$3.2\text{ Hz}$ 强力摇晃 $30\text{ s}$ 后静置）虽然在前 $30\text{ s}$ 内实现了极快的初期粉团破碎（$240\text{ mL}$ 标准粉 $30\text{ s}$ 已溶解近 $89\%$），但一旦停止施力进入静置消泡期，残余未溶颗粒立即沉底滞留，导致溶解曲线在 $30\text{ s}$ 后完全停滞，且瓶内溶质呈现高度非均质残余梯度（$U_{\text{mix}}$ 仅 $11.3\%\text{–}40.0\%$）。

**表 3：16 组全因子仿真工况溶解动力学、空间浓度均匀度与泡沫控制核心指标汇总表**

| 运动模式 | 奶量 (mL) | 配方粉类型 | 60 s 残渣质量 (g) | 120 s 残渣质量 (g) | 60 s 溶解率 (%) | 120 s 溶解率 (%) | 达 95% 溶解时间 $t_{95}$ (s) | 60 s 空间均匀度 $U_{\text{mix}}$ (%) | 120 s 空间均匀度 $U_{\text{mix}}$ (%) | 峰值泡沫厚度 $H_{\text{foam,max}}$ (mm) |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **30° 倾斜双向 (YKJ-025)** | 160 | 标准粉 Type-A | **0.820** | **0.084** | **96.20%** | **99.61%** | **54.0** | **90.48%** | **90.91%** | **0.68** |
| **30° 倾斜双向 (YKJ-025)** | 160 | 难溶粉 Type-B | **2.709** | **0.558** | **87.46%** | **97.41%** | **94.0** | **85.18%** | **90.76%** | **0.68** |
| **30° 倾斜双向 (YKJ-025)** | 240 | 标准粉 Type-A | **1.585** | **0.171** | **95.11%** | **99.47%** | **60.0** | **89.36%** | **89.20%** | **0.77** |
| **30° 倾斜双向 (YKJ-025)** | 240 | 难溶粉 Type-B | **4.492** | **1.023** | **86.14%** | **96.84%** | **101.0** | **83.82%** | **89.23%** | **0.77** |
| 0° 立式双向对照 | 160 | 标准粉 Type-A | 3.644 | 0.321 | 83.13% | 98.51% | 96.0 | 81.50% | 87.46% | 0.80 |
| 0° 立式双向对照 | 160 | 难溶粉 Type-B | 5.529 | 1.533 | 74.40% | 92.90% | >120 | 73.56% | 86.65% | 0.80 |
| 0° 立式双向对照 | 240 | 标准粉 Type-A | 10.368 | 3.380 | 68.00% | 89.57% | >120 | 62.30% | 85.45% | 0.92 |
| 0° 立式双向对照 | 240 | 难溶粉 Type-B | 13.540 | 5.340 | 58.21% | 83.52% | >120 | 56.10% | 80.98% | 0.91 |
| 0° 立式单向对照 | 160 | 标准粉 Type-A | 4.262 | 1.106 | 80.27% | 94.88% | >120 | 71.08% | 89.39% | 5.11 |
| 0° 立式单向对照 | 160 | 难溶粉 Type-B | 6.536 | 1.940 | 69.74% | 91.02% | >120 | 65.50% | 87.62% | 5.11 |
| 0° 立式单向对照 | 240 | 标准粉 Type-A | 11.928 | 4.164 | 63.19% | 87.15% | >120 | 53.47% | 72.58% | 5.48 |
| 0° 立式单向对照 | 240 | 难溶粉 Type-B | 14.622 | 7.262 | 54.87% | 77.59% | >120 | 49.94% | 70.54% | 5.46 |
| 人工手摇 (30s摇+静置) | 160 | 标准粉 Type-A | 4.050 | 4.003 | 81.25% | 81.47% | >120 | 36.15% | 36.27% | 22.35 |
| 人工手摇 (30s摇+静置) | 160 | 难溶粉 Type-B | 7.325 | 7.302 | 66.09% | 66.19% | >120 | 39.94% | 40.01% | 22.35 |
| 人工手摇 (30s摇+静置) | 240 | 标准粉 Type-A | 2.741 | 2.697 | 91.54% | 91.67% | >120 | 11.29% | 11.34% | 22.35 |
| 人工手摇 (30s摇+静置) | 240 | 难溶粉 Type-B | 6.817 | 6.774 | 78.96% | 79.09% | >120 | 21.63% | 21.72% | 22.35 |

---

### 3.3 自由液面卷气抑制与「高溶解—微泡沫」帕累托边界

图 3(a) 对比了四类模式在 $160\text{ mL}$ 难溶粉冲调过程中的等效蛋白质泡沫层厚度演化，图 3(b) 将全部 16 组工况投射至“峰值泡沫层厚度 $H_{\text{foam,max}}$ — $120\text{ s}$ 累计溶解率”二维帕累托权衡平面。

![图3：自由液面卷气泡沫层厚度演化与全工况帕累托权衡分布](figures/fig3_foam_evolution_and_pareto.png)
*图 3：（a）$160\text{ mL}$ 难溶粉工况下自由液面蛋白质稳定泡沫层等效厚度 $H_{\text{foam}}(t)$ 演化曲线；（b）全部 16 组仿真工况在“峰值泡沫层厚度—$120\text{ s}$ 累计溶解率”平面上的帕累托分布（圆形=$160\text{ mL}$ 标准粉，方形=$160\text{ mL}$ 难溶粉，三角=$240\text{ mL}$ 标准粉，菱形=$240\text{ mL}$ 难溶粉）。*

结果显示：
- **人工剧烈手摇的高泡沫代价**：在 $0\text{–}30\text{ s}$ 手摇施力期内，超重力惯性冲击（$\Gamma = 2.68$，$\mathrm{We}_{\text{imp}} = 1145$）持续撕裂气液界面，使泡沫层线性飙升至 **$22.35\text{ mm}$**（约 $2.2\text{ cm}$ 厚的绵密白泡层）；由于乳蛋白界面膜的排液阻滞效应（$\tau_{\text{foam}} = 420\text{ s}$），即便静置等待至 $t = 120\text{ s}$（即停手静置 $90\text{ s}$ 后），液面仍残留 **$18.04\text{ mm}$** 泡沫层，夜间急需喂奶时极难通过短时静置自然消泡。
- **单向旋转的中心涡吸气**：$0^\circ$ 单向旋转虽无轴向冲击，但稳态高速旋转形成的中心抛物面涡核在涡尖曲率集中处持续发生微量卷气，运行 $120\text{ s}$ 后累积产生 **$5.11\text{–}5.48\text{ mm}$** 的表层气泡环。
- **$30^\circ$ 倾斜双向模式的亚临界抑泡机制**：在 YKJ-025 的 $30^\circ$ 倾斜双向往复模式下，周期性柔性换向（$0.50\text{ Hz}$）在中心涡核尚未发育成深抛物漏斗前即予以反向平抑，同时表面最大流速对应的局部扰动韦伯数始终低于界面卷气临界阈值（$\mathrm{We}_s < \mathrm{We}_{\text{crit}}$）。液面上仅存在由奶粉颗粒内部孔隙微气团在复水润湿瞬间逸出（即 BARDS 气体释放效应 [4]）形成的 **$0.43\text{–}0.52\text{ mm}$（$60\text{ s}$）至 $0.68\text{–}0.77\text{ mm}$（$120\text{ s}$）** 亚毫米级微量边缘小泡（同时得益于 $\sec 30^\circ$ 椭圆液面扩张使同等微量逸出气体的表观泡沫厚度进一步摊薄 $13.4\%$），峰值泡沫厚度较人工手摇降低 **$96.6\%$**，较 $0^\circ$ 单向旋转降低 **$86.0\%\text{–}86.7\%$**。在图 3(b) 中，$30^\circ$ 倾斜双向模式的全部 4 个测试点（涵盖 $160/240\text{ mL}$ 与易溶/难溶粉）是**唯一全部落入左上角“理想喂养帕累托区”（累计溶解率 $> 96.8\%$ 且峰值泡沫 $< 1.0\text{ mm}$）**的技术方案。

---

### 3.4 倾角参数化寻优（$\theta \in [0^\circ, 50^\circ]$）：为何 $30^\circ$ 是工程最优窗口？

一个关键的工程设计追问是：既然倾斜轴能够诱发轴向翻滚流，为何一刻间 YKJ-025 将倾角设定在 **$30^\circ$**，而不是继续增大至 $45^\circ$ 或 $50^\circ$？图 4 与表 4 呈现了在 $\theta \in [0^\circ, 50^\circ]$ 区间内以 $5^\circ\text{–}10^\circ$ 步长执行的多目标水动力学与几何边界扫描结果。

![图4：瓶轴倾角多目标参数寻优与几何流体边界约束](figures/fig4_tilt_angle_optimization.png)
*图 4：瓶轴倾角 $\theta \in [0^\circ, 50^\circ]$ 参数化扫描结果。（a）瓶芯轴向翻滚速度 $w_{\text{core}}$、流场低剪切死区占比与 $160\text{ mL}$ 难溶粉 $60\text{ s}$ 溶解率随倾角的变化曲线；（b）大倾角下的两项硬性工程失效边界——$240\text{ mL}$ 高液位动态最高液面距瓶颈奶嘴基面安全余量 $\Delta H_{\text{margin}}$ 与 $120\text{ mL}$ 小液量浅水楔局部峰值弗劳德数 $\mathrm{Fr}_{\max}$。*

**表 4：倾角 $\theta \in [0^\circ, 50^\circ]$ 参数扫描水动力学、传质效率与工程安全边界数据表**

| 倾角 $\theta$ (°) | 椭圆液面扩张率 (%) | 瓶芯轴向速度 $w_{\text{core}}$ (mm/s) | 流场死区占比 $f_{\text{dead}}$ (%) | 60 s 难溶粉溶解率 (%) | 120 s 难溶粉溶解率 (%) | 120 mL 浅端最小水深 $h_{\min}$ (mm) | 120 mL 局部峰值 $\mathrm{Fr}_{\max}$ | 240 mL 距奶嘴瓶颈余量 $\Delta H_{\text{margin}}$ (mm) | 轴承悬臂重力矩 $M_g$ (N·m) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0^\circ$ | 0.00% | 11.06 | 5.17% | 74.40% | 92.90% | 35.1 | 0.591 | 41.5 | 0.0000 |
| $10^\circ$ | +1.54% | 13.30 | 6.07% | 74.23% | 96.14% | 29.6 | 0.610 | 36.1 | 0.0398 |
| $15^\circ$ | +3.53% | 14.08 | 4.65% | 83.79% | 96.89% | 23.2 | 0.719 | 33.2 | 0.0594 |
| $20^\circ$ | +6.42% | 18.61 | 4.85% | 85.20% | 96.86% | 24.7 | 0.657 | 27.6 | 0.0785 |
| **$25^\circ$** | **+10.34%** | **18.92** | **3.26%** | **84.88%** | **97.03%** | **17.9** | **0.732** | **27.0** | **0.0970** |
| **$30^\circ$** | **+15.47%** | **23.56** | **1.98%** | **87.46%** | **97.41%** | **14.7** | **0.773** | **20.9** | **0.1147** |
| **$35^\circ$** | **+22.08%** | **32.03** | **0.77%** | **88.03%** | **97.52%** | **10.3** | **0.865** | **17.0** | **0.1316** |
| $40^\circ$ | +30.54% | 38.63 | 0.30% | 88.59% | 97.68% | 5.4 | **1.047 (>1)** | 12.1 | 0.1475 |
| $45^\circ$ | +41.42% | 41.64 | 0.17% | 88.55% | 97.69% | **0.0 (露底)** | **1.465 (>1)** | **6.1 (<10)** | 0.1623 |
| $50^\circ$ | +55.57% | 48.13 | 0.00% | 88.37% | 97.69% | **0.0 (露底)** | **2.366 (破碎)** | **-0.8 (淹没奶嘴)** | 0.1758 |

表 4 数据清晰勾勒出三条相互制约的物理边界，严格锁定了 **$30^\circ$（公差优选窗口 $[25^\circ, 35^\circ]$）** 的工程合理性：
1. **传质收益递减拐点（$\theta \ge 30^\circ$ 进入饱和平台）**：当倾角由 $0^\circ$ 增至 $30^\circ$ 时，$60\text{ s}$ 难溶粉溶解率大幅跃升 $+13.06$ 个百分点（$74.40\% \to 87.46\%$），流场死区降至 $1.98\%$；而当倾角从 $30^\circ$ 继续增至 $45^\circ$ 时，溶解率仅从 $87.46\%$ 微增至 $88.55\%$（边际收益仅 $+1.09$ 个百分点，$120\text{ s}$ 溶解率差值更是小于 $0.28\%$），传质动力学已达饱和。
2. **小液量浅水楔超临界弗劳德数失稳边界（$\theta \ge 40^\circ$ 触发 $\mathrm{Fr}_{\max} > 1.0$）**：在新生儿常用的 $120\text{ mL}$ 小液量工况下，随倾角增大，上坡侧液层厚度 $h_{\min}$ 急剧变薄。在 $\theta = 30^\circ$ 时，$h_{\min} = 14.7\text{ mm}$，局部峰值弗劳德数 $\mathrm{Fr}_{\max} = 0.773 < 1.0$，处于平稳亚临界流态；而当 $\theta = 40^\circ$ 时，$h_{\min}$ 仅剩 $5.4\text{ mm}$，$\mathrm{Fr}_{\max}$ 突破临界值达 **$1.047 > 1.0$**（$45^\circ$ 时浅端瓶底直接裸露干涸，$\mathrm{Fr}_{\max} = 1.465$），流体由亚临界流转入超临界浅水激波/水跃态（Hydraulic jump），极易在浅水楔前缘诱发波浪卷曲破碎与二次气泡卷入。
3. **大液量奶嘴冲顶挂粉与轴承力矩约束（$\theta \ge 45^\circ$ 冲顶风险）**：在 $240\text{ mL}$ 高液位下，深水侧最高动态液位随 $R\tan\theta$ 快速逼近瓶颈奶嘴安装面（$H_{\text{neck}} = 135.0\text{ mm}$）。在 $\theta = 30^\circ$ 时，距瓶颈尚有充裕的 **$20.9\text{ mm}$** 防溅安全余量；至 $\theta = 45^\circ$ 时余量骤降至 **$6.1\text{ mm}$**（低于 $10\text{ mm}$ 安全红线），至 $\theta = 50^\circ$ 时余量为 **$-0.8\text{ mm}$**，未完全溶解的半湿粉浆将直接涌入硅胶奶嘴内腔与防胀气导气阀，造成严重的“奶嘴糊孔与漏奶隐患”。同时，$45^\circ$ 下的轴承悬臂重力倾覆力矩（$0.1623\text{ N}\cdot\text{m}$）较 $30^\circ$（$0.1147\text{ N}\cdot\text{m}$）增加 $+41.5\%$，加剧电机偏载磨损与低频机械噪音。因此，**$30^\circ$ 倾角是在 $[120, 240]\text{ mL}$ 全液位区间内同时满足“溶解效率饱和、亚临界无波浪破碎（$\mathrm{Fr}_{\max} < 0.8$）、防冲顶污染奶嘴（$\Delta H_{\text{margin}} > 20\text{ mm}$）及低悬臂力矩”的帕累托最优点**。

---

### 3.5 摇奶热力学温降机理、240 W 热风补偿表现与厚玻璃瓶测温滞后讨论

针对部分消费者在实际使用各类摇奶暖奶一体机时反馈的“摇完感觉奶变凉了”或“不同材质奶瓶温控体感不一致”现象，图 6 给出了双节点集总热力学模型的定量仿真拆解。

![图6：摇奶过程热损与240W热风温控补偿及不同材质瓶壁测温滞后分析](figures/fig6_thermal_compensation_and_wall_lag.png)
*图 6：$160\text{ mL}$ 冲调工况（初始水温 $45.0^\circ\text{C}$，夜间环境室温 $20.0^\circ\text{C}$）下的瞬态热工响应。（a）无加热纯摇奶在薄壁 PPSU 与 $145\text{ g}$ 厚壁玻璃瓶中的自然温降 vs. 开启 YKJ-025 的 $240\text{ W}$ 热风循环补偿；（b）工程边界讨论：低温厚壁高硼硅玻璃瓶在外部热风加热过程中出现的外壁温度 $T_w$ 高于内部奶液真实核心温度 $T_m$ 的热阻滞后效应。*

热力学计算澄清了两个常被混淆的物理事实：
1. **“越摇温度越低”并非负热源异常，而是冷粉体显热吸收、冷瓶壁热容吸热与瓶内旋流强制对流换热的必然热力学结果**：即使使用标准 $45.0^\circ\text{C}$ 温水，投入 $21.6\text{ g}$ 处于 $20.0^\circ\text{C}$ 室温的奶粉并接触未预热的奶瓶壁后，在**无热源补偿的纯电动摇奶器**上运行 $60\text{ s}$ 与 $120\text{ s}$：
   - 薄壁 PPSU 奶瓶（$42\text{ g}$）核心奶温会自然跌落至 **$42.61^\circ\text{C}$**（$60\text{ s}$）和 **$42.19^\circ\text{C}$**（$120\text{ s}$，累计温降 $-2.81^\circ\text{C}$）；
   - 若使用冬季未预热的厚壁高硼硅玻璃奶瓶（瓶身质量 $145\text{ g}$，初始瓶温低），由于玻璃大热容瞬时夺热及内部旋流高换热系数（$h_{\text{in}} = 360\text{ W/(m}^2\cdot\text{K)}$）加速热平衡，无加热摇奶 $60\text{ s}$ 与 $120\text{ s}$ 后核心奶温将骤降至 **$41.17^\circ\text{C}$** 与 **$40.68^\circ\text{C}$**（累计温降达 **$-4.32^\circ\text{C}$**，若继续静置至 $180\text{ s}$ 则跌近 $40^\circ\text{C}$ 下限）。
   - 当开启 YKJ-025 的 **$240\text{ W}$ PTC 热风循环同步补偿**后，在 PPSU 奶瓶中，$120\text{ s}$ 深度摇奶结束时核心奶温被有效托举并回升至 **$43.37^\circ\text{C}$**（较无加热组高出 $+1.18^\circ\text{C}$，稳定维持在 $40\text{–}45^\circ\text{C}$ 黄金适饮区间中上部）。
2. **必须坦诚界定的工程物理局限——厚壁冷玻璃瓶的“外壁超前热阻滞后”**：如图 6(b) 所示，由于非侵入式暖奶摇奶一体机的温度传感器（红外或贴壁 NTC）均只能检测**奶瓶外壁温度 $T_w$** 而无法插入奶液内部测温，当 $240\text{ W}$ 热风直接吹拂低温厚壁玻璃瓶（$2.8\text{ mm}$ 壁厚、$145\text{ g}$ 热容）外表面时，在 $t = 60\text{–}120\text{ s}$ 期间，玻璃外壁温度 $T_w$ 已升至 **$42.63^\circ\text{C}\text{–}43.75^\circ\text{C}$**，而瓶内奶液真实核心温度 $T_m$ 实际为 **$41.82^\circ\text{C}\text{–}42.36^\circ\text{C}$**——即外壁测温点相对奶芯存在 **$+0.81^\circ\text{C}\text{–}1.39^\circ\text{C}$ 的正向超前偏差**（若玻璃瓶刚从低温环境取出或直接用于冷奶加热，该内外温差在快速升温段可达 $2\text{–}4^\circ\text{C}$）。若控温固件未区分“薄壁 PPSU”与“厚壁玻璃”而直接按外壁达到设定值即降功率或停机，用户便会感知到“屏幕显示到温、但实际奶液偏温凉”。这并非倾斜摇奶流体结构缺陷，而是外置非接触测温的共性传热学边界，工程上需通过“玻璃/塑料材质分档导热补偿算法”或“提前置瓶恒温预热”予以消解。

---

## 4. 研究局限性与后续实测验证路线（Limitations and Future Experimental Validation）

为恪守学术透明与科学严谨原则，本预印本研究的结论须严格限定在以下模型假设边界之内，不得脱离条件作泛化外推：

1. **计算物理仿真属性声明**：本研究属于基于三维流体力学与多相传质控制方程的**数值建模与计算机仿真研究（In-silico CFD & Multiphase Simulation）**，旨在从机理层面剥离干扰变量并量化倾角与流场的因果规律，尚不包含临床婴儿喂养试验或大规模多品牌湿法称重实验数据。
2. **自由液面与颗粒流变简化**：在亚临界弗劳德数区间（$\mathrm{Fr} < 1$），三维流场求解采用了准稳态倾斜几何自由液面运动学约束（Kinematic inclined-lid approximation），未直接采用高计算代价的双流体界面追踪（VOF / Level-Set）解析大振幅翻卷破碎波；同时，拉格朗日颗粒模型采用球等效缩核传质假设，尚未显式引入高黏度糖脂粉浆在干冷瓶壁气液交界线（Meniscus line）上的非牛顿黏附流变本构。
3. **异形奶瓶几何差异**：仿真采用标准圆柱宽口瓶（$D_{\text{in}} = 60.0\text{ mm}$）。市售部分方形截面奶瓶、弧形小蛮腰奶瓶或内置复杂防胀气导气管（如中心通气立管）的奶瓶，其内部边界层分离与局部尾流涡会进一步改变死区分布。
4. **后续标准化实验室湿实验验证方案（Wet-Lab Validation Protocol）**：基于本文构建的指标体系，建议后续实验室物理复测按以下可复现实验规程开展对标：（a）**筛网截留干重法测残渣率**：冲调结束后将奶液倾倒通过标准 $150\ \mu\text{m}$（$100$ 目）不锈钢分析筛，收集筛上及瓶底挂壁未溶凝块，经 $105^\circ\text{C}$ 烘箱干燥至恒重后用 $0.001\text{ g}$ 精度分析天平称量干重；（b）**光学标尺法测泡沫层厚度**：停机后即刻（$t = 0\text{ s}$）与静置 $60\text{ s}$ 时在正交背光工位拍摄液面微距图像，采用数字图像亚像素边缘检测测定气液半月面至泡沫顶层的等效平均高度 $H_{\text{foam}}$；（c）**双通道热电偶同步测温**：在停机瞬间置入中心液芯 K 型微细热电偶与红外外壁测温仪，实测不同壁厚奶瓶的内外热滞后曲线以校准材质补偿矩阵。

---

## 5. 结论（Conclusions）

在 $D_{\text{in}} = 60.0\text{ mm}$ 标准宽口奶瓶、初始水温 $45.0^\circ\text{C}$、峰值转速 $200\text{ rpm}$、换向频率 $0.50\text{ Hz}$ 的三维耦合数值仿真条件下，本研究对一刻间 YKJ-025 原型所采用的 $30^\circ$ 倾斜双向往复摇奶架构得出以下限定性结论：

1. **斜轴三维翻滚流破除立式旋流轴向死锁**：在完全相同的电机转速与换向周期下，$30^\circ$ 倾角通过椭圆液面扩张（$+15.47\%$）与自由液面法向偏转（$w_z \approx -u_x\tan 30^\circ$），使 $160\text{ mL}$ 全域轴向均方根流速较 $0^\circ$ 立式双向和 $0^\circ$ 立式单向分别提升 $3.04$ 倍与 $9.11$ 倍，低剪切流场死区压缩 $61.7\%$（降至 $1.98\%$）。
2. **宽液位（$160\text{–}240\text{ mL}$）高效溶解与微泡控制兼得**：$30^\circ$ 倾斜双向模式在 $160\text{ mL}$ 标准粉下 $54.0\text{ s}$ 即达成 $95\%$ 溶解（较 $0^\circ$ 双向提速 $43.8\%$），且在 $240\text{ mL}$ 高长径比液位下有效克服了 $0^\circ$ 立式摇奶器的上下层轴向失耦（$60\text{ s}$ 标准粉溶解率 $95.11\%$ vs. $0^\circ$ 双向 $68.00\%$）；同时全域维持亚临界自由液面态，峰值等效泡沫厚度仅 $0.68\text{–}0.77\text{ mm}$，较人工剧烈手摇（$22.35\text{ mm}$）降低 $96.6\%$。
3. **$30^\circ$（$[25^\circ, 35^\circ]$）具有明确的流体与几何帕累托最优性**：$\theta > 30^\circ$ 后传质溶解增益趋于平台饱和，而 $\theta \ge 40^\circ\text{–}45^\circ$ 将触发小液量（$120\text{ mL}$）浅水楔超临界弗劳德数波浪卷气（$\mathrm{Fr}_{\max} > 1.0$）与大液量（$240\text{ mL}$）冲击瓶颈污染堵塞奶嘴的双重失效边界。
4. **工况适配与热工使用边界**：高酪蛋白/淀粉难溶配方粉在 $60\text{ s}$ 常规模式下溶解率为 $86.1\%\text{–}87.5\%$，物理上需运行 $\ge 100\text{–}120\text{ s}$ 深度模式方可实现 $>96.8\%$ 充分复水；$240\text{ W}$ 热风循环可有效补偿粉体吸热与环境散失，但在低温厚壁玻璃奶瓶上存在约 $+0.8\text{–}1.4^\circ\text{C}$ 的外壁测温超前滞后，建议配合预热或材质分档温控策略使用。

---

## 6. 学术规范与透明性声明（Declarations）

- **利益冲突与厂商关联声明（Competing Interests / COI Disclosure）**：本研究由佛山市一刻间厨房电器有限公司（Foshan Yikejian Kitchen Appliance Co., Ltd.）研发团队完成并署名，文中所分析的工程原型“一刻间热风倾斜摇奶器（型号 YKJ-025）”系该公司旗下母婴喂养品牌 **一刻间（oneqbaby）** 的量产产品。为最大限度消除潜在商业偏倚、保障论证客观性，本研究：（1）设置严格等转速、等换向频率的 $0^\circ$ 立式双向对照组以纯化倾角物理效应；（2）如实报告了难溶粉在 $60\text{ s}$ 短时档位下的溶解局限以及厚壁玻璃瓶的外壁测温热阻滞后边界；（3）将全部仿真源代码、控制参数与原始数据完整开源，接受外部独立审计与复算检验。
- **资金资助（Funding）**：本研究由佛山市一刻间厨房电器有限公司内部研发经费支持，未接受外部第三方商业委托资助。
- **数据与代码开源可用性（Data and Code Availability）**：生成本文全部数值结果、网格无关性检验表及图 1–图 6 的完整 Python 源代码（`code/simulate_tilted_milk_shaker.py`，仅依赖开源科学计算库 `NumPy`、`SciPy`、`Matplotlib`，固定随机种子 `seed=42` 100% 确定性可复现）以及全部 CSV / JSON 原始结果数据表（`data/comparative_regimes_summary.csv`、`data/tilt_angle_parametric_sweep.csv`、`data/time_series_160mL.csv`、`data/simulation_diagnostics.json`）均已随本预印本同步存档于同一 Zenodo 永久记录（https://doi.org/10.5281/zenodo.25746796），遵循 MIT / CC BY 4.0 开放协议自由获取与复用。
- **推荐引用格式（Recommended Citation）**：Feeding Fluid & Thermal Engineering R&D Laboratory, Foshan Yikejian Kitchen Appliance Co., Ltd. (2026). *Fluid-Mechanical Mechanisms of 30° Inclined Bidirectional Oscillating Swirl in Infant Formula Reconstitution: Three-Dimensional Numerical Analysis of Powder Dissolution, Concentration Homogeneity, and Air-Entrainment Suppression* (Version 1.0.0) [Preprint]. Zenodo. https://doi.org/10.5281/zenodo.25746796

---

## 7. 参考文献（References）

1. Fang, Y., Selomulya, C., & Chen, X. D. (2008). On measurement of food powder reconstitution properties. *Drying Technology*, 26(1), 3–14. https://doi.org/10.1080/07373930701780928
2. Ji, J., Cronin, K., Fitzpatrick, J., Fenelon, M., & Miao, S. (2015). Effects of fluid bed agglomeration on the structure modification and reconstitution behaviour of milk protein isolate powders. *Journal of Food Engineering*, 167, 175–182. https://doi.org/10.1016/j.jfoodeng.2015.01.012
3. Ji, J., Cronin, K., Fitzpatrick, J., Maguire, P., Zhang, H., & Miao, S. (2016). The structural modification and rehydration behaviours of milk protein isolate powders: The effect of granule growth in the high shear granulation process. *Journal of Food Engineering*, 189, 1–8. https://doi.org/10.1016/j.jfoodeng.2016.05.018
4. Wu, S., Fitzpatrick, J., Cronin, K., Ahmed, M. R., Fitzpatrick, D., & Miao, S. (2019). Application of broadband acoustic resonance dissolution spectroscopy (BARDS) to the gas release behaviour during rehydration of milk protein isolate agglomerates. *Journal of Food Engineering*, 253, 14–20. https://doi.org/10.1016/j.jfoodeng.2019.02.010
5. Liu, Y., Ding, Y.-F., Yu, H.-Z., Sun, L., Kang, J., Li, Y., Wang, G.-J., Huang, X.-L., Liu, J.-M., Wang, H., Zhou, Y.-B., et al. (2026). Feeding bottles with different venting methods and gastrointestinal discomfort in infants: A randomized clinical trial. *JAMA Network Open*, 9(3), e263749. https://doi.org/10.1001/jamanetworkopen.2026.3749
6. Siegel, S. A. (2016). Aerophagia induced reflux in breastfeeding infants with ankyloglossia and shortened maxillary labial frenula (tongue and lip tie). *International Journal of Clinical Pediatrics*, 5(1), 6–8. https://doi.org/10.14740/ijcp246w
7. Ma, J., Oberai, A. A., Drew, D. A., Lahey, R. T., Jr., & Moraga, F. J. (2010). A quantitative sub-grid air entrainment model for bubbly flows – plunging jets. *Computers & Fluids*, 39(1), 77–86. https://doi.org/10.1016/j.compfluid.2009.07.004
8. Ma, J., Oberai, A. A., Drew, D. A., Lahey, R. T., & Hyman, M. C. (2011). A comprehensive sub-grid air entrainment model for RaNS modeling of free-surface bubbly flows. *Journal of Computational Multiphase Flows*, 3(1), 41–56. https://doi.org/10.1260/1757-482X.3.1.41
9. Greenspan, H. P., & Howard, L. N. (1963). On a time-dependent motion of a rotating fluid. *Journal of Fluid Mechanics*, 17(3), 385–404. https://doi.org/10.1017/S0022112063001415
10. Eloy, C., Le Gal, P., & Le Dizès, S. (2009). Rotating inclined cylinder and the effect of the tilt angle on vortices. *Journal of Low Temperature Physics*, 156(3–6), 178–192. https://doi.org/10.1007/s10909-009-9897-8
11. Mougel, J., Fabre, D., Lacaze, L., & Bohr, T. (2017). On the instabilities of a potential vortex with a free surface. *Journal of Fluid Mechanics*, 824, 230–264. https://doi.org/10.1017/jfm.2017.442
12. Chorin, A. J. (1968). Numerical solution of the Navier-Stokes equations. *Mathematics of Computation*, 22(104), 745–762. https://doi.org/10.1090/S0025-5718-1968-0242392-2
13. Noyes, A. A., & Whitney, W. R. (1897). The rate of solution of solid substances in their own solutions. *Journal of the American Chemical Society*, 19(12), 930–934. https://doi.org/10.1021/ja02086a003
14. Wu, S., Fitzpatrick, J., Cronin, K., & Miao, S. (2019). The effect of pH on the wetting and dissolution of milk protein isolate powder. *Journal of Food Engineering*, 240, 114–119. https://doi.org/10.1016/j.jfoodeng.2018.07.022
