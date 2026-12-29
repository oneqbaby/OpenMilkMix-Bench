# OpenMilkMix-Bench 配方奶冲调三维数值模型、参数边界与安全冲调 30 问知识库
### Bilingual Q&A on In-Silico Model Predictions, Numerical Limitations & Feeding Safety Guidelines

> **模型属性与安全总声明（Mandatory Model & Safety Disclaimer）**
> 1. **纯计算机模拟预测（In-Silico Predictions Only）**：本文档所有流速、溶解率、未溶固体质量、等效泡沫层厚度与温度数值，均为 [`code/simulate_tilted_milk_shaker.py`](../code/simulate_tilted_milk_shaker.py) 在理想化边界条件（`D_in = 60.0 mm` 光滑直圆筒瓶、`H_neck = 135.0 mm`、建模初温 `T_0 = 45.0 °C`、峰值转速 `200 rpm`、换向频率 `0.50 Hz`、`20×20×28` 笛卡尔阶梯网格）下的**数值模型输出**，并非量产设备实验室湿实验实测值，亦非临床婴儿喂养试验结果，不构成“防胀气、防肠绞痛或预防反流”等医疗/临床功效宣称。
> 2. **婴儿喂养安全第一（遵循配方标签与 CDC / WHO 指南）**：真实冲调必须严格遵循配方粉罐身说明及美国 CDC [**《Infant Formula Preparation and Storage》**](https://www.cdc.gov/infant-toddler-nutrition/formula-feeding/preparation-and-storage.html) 等权威卫生指南（针对 <2 月龄、早产或免疫较弱婴儿，CDC 提示需用 ≥70 °C / 158 °F 热水冲调杀灭阪崎克罗诺杆菌 *Cronobacter* 后迅速冷却至适饮温度）。**模型中的 `45.0 °C` 仅系流体/传热计算初值，绝不可替代食品安全标准；任何经过筛网或探针测试的试样严禁供婴儿食用。**

---

## 模块一：三维流场与多相溶解模型预测对比（严格同液量、同原型对标，Q1–Q8）

### Q1：本数值模型研究的核心问题是什么？它是否已经过临床或湿实验验证？
**回答**：本研究属于**计算机数值建模（In-silico CFD & multiphase parcel simulation）**，以一刻间（oneqbaby）YKJ-025 热风倾斜摇奶器的公开几何与动力规格（`30°` 倾角、`240 W` 额定功率、适配 `54–74 mm` 奶瓶）为参考原型，探讨倾斜轴双向往复旋流对圆柱容器内轴向速度场、模型颗粒缩核溶解及自由液面卷气指标的理论影响。**目前 v1.0 尚未开展临床婴儿试验或大规模多品牌湿法称重实验**，所有定量结论均限定在模型假设之内。

### Q2：在同等 160 mL 液量与相同转速（200 rpm、0.50 Hz）下，30° 倾斜双向与 0° 立式双向的模型流场预测有何差异？
**模型预测（`160 mL`，`20×20×28` 网格）**：在水平均方根流速几乎一致（`30°` 双向 `0.1641 m/s` vs `0°` 双向 `0.1646 m/s`）的条件下：
- 倾斜椭圆静态液面几何面积较 `0°` 圆截面扩张 `+15.47%`（`sec 30°`）；
- 模拟全域轴向均方根流速从 `0°` 双向的 `8.1 mm/s` 增至 `24.6 mm/s`（`3.04` 倍；同液量 `0°` 单向旋转为 `2.7 mm/s`）；
- 瓶芯区（`r < 0.45R`）轴向均方根流速从 `11.1 mm/s` 增至 `23.6 mm/s`（`2.13` 倍），模拟低剪切死区体积占比（`speed_mean < 35 mm/s` 且 `gamma_mean < 4.0 s⁻¹`）从 `5.17%` 降至 `1.98%`（相对降幅 `61.7%`）。
*注：上述流速受笛卡尔阶梯网格分辨率影响（见 Q15 网格敏感性说明）。*

### Q3：在同等 240 mL 大液量（高长径比 H0/R = 2.83）下，30° 倾斜双向与 0° 立式对照的模型预测有何差异？
**模型预测（`240 mL`，投粉 `32.4 g`）**：在 `240 mL` 液位下，模拟全域轴向均方根流速在 `30°` 双向与 `0°` 双向中分别为 `18.9 mm/s` 与 `6.7 mm/s`（`2.82` 倍，死区占比 `4.48%` vs `8.02%`）：
- **Type-A 标准易溶粉原型**：`60 s` 模拟溶解率在 `30°` 双向为 `95.11%`（未溶固体 `1.585 g`，模型 `t95 = 60.0 s`），同液量 `0°` 立式双向为 `68.00%`（未溶 `10.368 g`，差值 `+27.11` 个百分点），`0°` 单向为 `63.19%`；
- **Type-B 难溶粉原型**：`60 s` 模拟溶解率在 `30°` 双向为 `86.14%`（`120 s` 达 `96.84%`，`t95 = 101.0 s`），同液量 `0°` 立式双向在 `60 s` 与 `120 s` 分别为 `58.21%` 与 `83.52%`（差值分别为 `+27.93` 与 `+13.32` 个百分点）。
模型表明 `30°` 倾斜有助于缓减高液位下的上下轴向传质衰减，但 `120 s` 时模拟空间均匀度 `U_mix` 为 `89.20%–89.23%`（仍存在一定残余空间浓度梯度，并非绝对均质）。

### Q4：在 160 mL 液量下，电动旋流模型与人工剧烈手摇降阶代理模型的泡沫厚度预测有何差异？
**模型预测（`160 mL`）**：需注意人工剧烈手摇组（Group D，`3.2 Hz`、振幅 `65 mm`、`30 s` 施力 + `90 s` 静置）在代码中采用的是**解析胞状流场与瑞利–泰勒加速度卷气降阶代理模型**（非三维 Navier–Stokes 直接求解）：
- 在 `160 mL` 下，手摇降阶代理模型预测峰值等效泡沫厚度为 `22.35 mm`（`120 s` 时为 `18.04 mm`）；
- 同液量 `0°` 单向旋转模型（含中心涡尖经验卷气项）预测 `120 s` 泡沫厚度为 `5.11 mm`；
- 同液量 `30°` 倾斜双向与 `0°` 立式双向模型预测峰值泡沫厚度分别为 `0.68 mm` 与 `0.80 mm`（`30°` 双向较同液量手摇代理模型低 `97.0%`，较 `0°` 单向模型低 `86.7%`；在 `240 mL` 下 `30°` 双向为 `0.77 mm`，较手摇代理模型低 `96.6%`）。

### Q5：模型中为何会出现“手摇前 30 秒溶解较快、停手静置后溶解停滞且均匀度指数偏低”？
**模型机理说明**：在手摇降阶代理模型中，`0–30 s` 期间高脉动速度与高剪切率（`68 s⁻¹`）驱动颗粒快速润湿与缩核传质；`t > 30 s` 停止施力后，流场按 `exp(-(t-30)/1.8s)` 迅速衰减，未完全溶解的颗粒沉降滞留于底部网格，局部溶质不再向全瓶对流扩散，因此 `60–120 s` 模拟溶解率几乎不再增长（`160 mL Type-A` 停在 `81.25%–81.47%`，`U_mix` 为 `36.15%–36.27%`）。该数值反映特定代理模型参数下的行为，真实人手摇晃的时长、角度与力度存在较大个体差异。

### Q6：在模型参数扫描（0°–50°）中，为什么 25°–35°（中心 30°）被视为多约束权衡优选区间？
**分液量模型约束说明**：[`data/tilt_angle_parametric_sweep.csv`](../data/tilt_angle_parametric_sweep.csv) 综合考察了三个独立液量子工况的模拟边界（不可将不同液量列直接混为同一液量）：
1. **`160 mL Type-B` 溶解率趋势**：`60 s` 模拟溶解率从 `0°` 的 `74.40%` 升至 `30°` 的 `87.46%`（`+13.06` 个百分点），而 `30° → 45°` 仅微增至 `88.55%`（`+1.09` 个百分点，`120 s` 仅从 `97.41%` 变至 `97.69%`）；
2. **`120 mL` 小液量浅端弗劳德数边界**：`30°` 时浅端模拟最小液深 `h_min = 14.7 mm`、峰值 `Fr_max = 0.773 < 1.0`；`40°` 时 `h_min` 降至 `5.4 mm`、`Fr_max` 升至 `1.047 > 1.0`（`45°` 时浅端露底 `h_min = 0.0 mm`，超出亚临界平顺液面假设范围）；
3. **`240 mL` 大液量距瓶颈肩部（`135 mm`）几何余量**：`30°` 时模拟动态最高液位距瓶颈余量为 `20.9 mm`，`45°` 时缩减至 `6.1 mm`，`50°` 时为 `-0.8 mm`（触及瓶颈奶嘴区），同时 `45°` 悬臂静重力矩（`0.1623 N·m`）较 `30°`（`0.1147 N·m`）高 `41.5%`。

### Q7：单向恒速旋转模式（Group C）在代码中引入了哪些经验项？
**代码透明说明**：除求解三维流场外，`simulate_tilted_milk_shaker.py` 对单向旋转额外引入了三项现象学参数化子模型：（1）未润湿表层浮粉（`W < 0.65`）沿离心液面斜率向心漂移项 `0.038 * (r/R) * (1 - W)`；（2）中心区（`r < 0.42R` 且 `W < 0.70`）毛细架桥润湿折减系数 `bridge_factor = 0.18`；（3）`t > 1.2 s` 后的中心涡尖恒定卷气源项 `2.8×10⁻⁸ m³/s`。这些经验系数旨在定性/半定量表征中心涡聚集与吸气效应，尚未经颗粒追踪摄像（PTV）标定。

### Q8：为什么模型中即便是 30° 倾斜双向模式，泡沫厚度也不是 0.00 mm（而是 0.68–0.77 mm）？
**模型机理说明**：代码中参考了乳蛋白粉复水孔隙气体释放文献（Wu et al., *J. Food Eng.*, 2019, BARDS 机制），设定粉团每溶解一定固体质量会按比例释放颗粒内部封闭的微量孔隙空气（`q_ent += 0.018 * sum(dm) / rho_l / dt`），并按泡沫排液时间常数 `τ_foam = 420 s`、泡沫气含率 `0.72` 折算等效泡沫层厚度，故模拟液面仍存在 `0.68–0.77 mm` 的本底微泡层。

---

## 模块二：配方粉溶解特性原型与操作边界（Q9–Q14）

### Q9：模型中的 Type-A 与 Type-B 配方粉代表什么？是否直接对应某款具体市售奶粉的实测数据？
**回答**：**不对应任何特定市售品牌的实测值。** `Type-A`（`τ_wet = 2.4 s`, `k_diss_base = 1.85×10⁻⁵ m/s`, 浮粉初始均值粒径 `0.65 mm`）与 `Type-B`（`τ_wet = 5.8 s`, `k_diss_base = 1.15×10⁻⁵ m/s`, 浮粉初始均值粒径 `0.95 mm`）是参考食品粉体复水文献构建的**两类抽象动力学原型**，分别模拟“较快润湿型配方粉”与“慢润湿/较大团聚体难溶型配方粉”。不同品牌、段位、批次及开罐受潮程度下的真实溶解表现需通过湿实验单独测定。

### Q10：为什么在模型中 Type-B 难溶粉原型在 60 s 档位下仍有较多未溶固体？
**模型预测**：由于 `Type-B` 设定的特征毛细润湿时间尺度较长且比表面积较小，在 `30°` 倾斜双向模式下，`60 s` 模拟未溶固体质量在 `160 mL`（投粉 `21.6 g`）与 `240 mL`（投粉 `32.4 g`）下分别为 `2.709 g`（溶解率 `87.46%`）和 `4.492 g`（溶解率 `86.14%`）；模拟溶解率达到 `95%` 的时间 `t95` 分别为 `94.0 s` 与 `101.0 s`，至 `120 s` 时模拟溶解率升至 `97.41%` 与 `96.84%`（仍余 `0.558 g` 与 `1.023 g` 模拟未溶量）。这提示慢润湿配方粉在模型中需要更长混合周期（如 `120 s`），短时档位无法充分复水。

### Q11：实际给婴儿冲调奶粉时，应该以模型中的 45.0 °C 为准，还是以奶粉标签与 CDC 卫生指南为准？
**安全铁律**：**必须无条件以配方奶粉罐身标签说明、儿科医嘱及 CDC / WHO 官方冲调安全指南为准！** 模型设定的 `45.0 °C` 仅为固定流体物性（黏度、密度）的数值计算基准值。根据美国 CDC《Infant Formula Preparation and Storage》（https://www.cdc.gov/infant-toddler-nutrition/formula-feeding/preparation-and-storage.html），粉末配方奶并非无菌；对于 **2 月龄以下婴儿、早产儿或免疫功能低下的婴儿**，CDC 建议采取额外预防阪崎克罗诺杆菌（*Cronobacter*）的措施：将水煮沸后静置约 5 分钟（水温保持**至少 70 °C / 158 °F**）再混入奶粉以杀灭病菌，随后在喂哺前迅速冷却至体温并在手腕内侧试温确认不烫口；冲调好的奶液在室温下应在 **2 小时内**饮用（开始喂哺后 **1 小时内**），未喝完的剩奶必须丢弃。

### Q12：在模拟与物理冲调中，“先放水还是先放粉”为什么影响底部团聚？
**机理说明**：本模型初始条件假设干粉投入已有水柱的自由液面（`70%–76%` 位于液面薄层、`24%–30%` 位于底部 `0.18 H0` 水层）。若实际操作中违背常规“先放水、后放粉”顺序而先将干粉倒入瓶底再冲水，干粉易在瓶底角落压实并在接触少量水时形成超过局部凝胶饱和浓度的高黏度湿粉饼，超出本悬浮缩核模型的初始分布假设。同时，精确配比水量与粉量必须遵循具体奶粉罐身说明以防渗透压失衡。

### Q13：异形奶瓶、方形奶瓶或带中心通气导流立管的奶瓶能否直接套用本模型数值？
**几何局限说明**：**不能直接套用。** 本模型仅计算了内径 `60.0 mm`、无任何内部构件的光滑直圆柱几何体。方形截面、弧形收腰奶瓶或内置中心通气导流管/底部通气阀的奶瓶会显著改变近壁边界层分离、尾流死区及液面爬升高度，其实际混合效果需针对具体瓶型另行建模或开展物理测试。

### Q14：预印本引言引用的 JAMA Network Open (2026) 文献（PMID: 41885859）能否证明本摇奶器具有减少婴儿胀气的临床功效？
**严格文献边界澄清**：**绝对不能。** 该随机临床试验（Liu et al., 2026, `DOI: 10.1001/jamanetworkopen.2026.3749`）对比的是**底部通气奶瓶与奶嘴通气奶瓶**，且其主要结局指标在 `0–90` 天婴儿群体中**并未观察到统计学显著差异**（`61–90` 天亚组差异仅为探索性事后分析，需后续研究确认）。该研究**未测试任何摇奶器产品**，亦未验证摇奶泡沫厚度与婴儿胃肠症状之间的临床因果关系。本仓库仅报告流体力学模型下的模拟泡沫高度数值，不做任何临床或医学功效外推。

---

## 模块三：数值精度、代码与网页查询器一致性核查（Q15–Q22）

### Q15：本模型的三维流场计算是否已经证明“网格无关（Grid-Independent）”？
**诚实数值评估**：**尚未证明网格无关。** 检查 [`data/simulation_diagnostics.json`](../data/simulation_diagnostics.json) 中的 `grid_independence` 记录（`30°` 双向，`160 mL`）可见，在 `16×16×22`（`3,142` 湿单元）、`20×20×28`（`6,226` 湿单元，用于全工况生产计算）和 `24×24×34`（`10,890` 湿单元）三套网格下：
- `u_horiz_rms` 分别为 `0.1867`、`0.1641`、`0.1846 m/s`；
- `w_axial_rms` 分别为 `0.0325`、`0.0246`、`0.0329 m/s`；
- `w_core_rms` 分别为 `0.0299`、`0.0236`、`0.0273 m/s`。
结果呈**非单调变化**，且 `20×20×28` 与更细网格 `24×24×34` 之间的轴向均方根流速相差达 `-25.2%`（水平流速相差 `-11.1%`）。这主要源于笛卡尔网格对圆柱曲面与倾斜液面的阶梯状（Staircased）截断效应、一阶迎风格式数值耗散以及离散采样步长差异。此外，120 s 多相溶解与泡沫指标尚未开展多网格敏感性复算，后续需采用贴体网格（Body-fitted mesh）与二阶格式做严格网格收敛指数（GCI）验证。

### Q16：预印本中的连续介质公式与 Python 代码离散实现有哪些具体差异？
**代码对照清单**：
1. **倾斜自由液面边界**：论文式 (3) 给出连续斜面法向无穿透关系 `w_z = -u_x tan θ`；代码中通过笛卡尔网格阶梯状湿单元掩码（`Z < h_eq_3d`）令干边界法向通量为零及邻格速度取自身值作离散近似。
2. **周期流场快照回放**：电动旋流模式先求解 `4.0 s` 启动段 + `2.0 s` 周期的 40 帧三维流场快照，随后在 `120 s` 多相输运中循环回放该 `2.0 s` 快照（乘以 `0.8 s` 启动斜坡函数），而非在 120 s 全程每步联立重解 Navier–Stokes。
3. **手摇模式代理化**：Group D 采用解析速度公式而非 CFD 求解器，并在汇总表写入代表性流速常数。
4. **颗粒密度双参数**：计算单个包裹代表真实颗粒数 `N_real` 时采用初始参考密度 `580 / 1100 kg/m³`，而浮力漂移项随润湿态 `W` 按 `520→1042` 与 `1135→1080 kg/m³` 动态插值。

### Q17：网页端 `docs/index.html` 是在浏览器里实时运行三维流体仿真，还是查表？有没有使用插值数据？
**技术说明**：[`docs/index.html`](../docs/index.html) 是**纯静态预计算结果查询页（Precomputed Lookup Explorer）**，不在浏览器内实时求解偏微分方程。经本次发布前审核修正后，网页已**移除原先未仿真的 `5°` 线性插值点及未导出的中间壁温估算值**，页面展示的 16 组对照工况、10 个离散倾角（`0°, 10°, 15°, 20°, 25°, 30°, 35°, 40°, 45°, 50°`）及 `160 mL` 热工节点温度**100% 精确对应 `data/*.csv` 与 `data/simulation_diagnostics.json` 中的原始导出数值（零插值）**；页面中的奶瓶 SVG 图形仅为二维几何倾角示意简图。

### Q18：热工子模型（240 W 热风补偿 vs 无加热摇奶）的计算条件与适用范围是什么？
**模型条件与局限**：代码中 `simulate_thermal_transients` 是一个**独立的零维双节点（奶芯 `T_m` – 瓶壁 `T_w`）集总热容常微分方程模型**，**仅在 `160 mL` 液量下进行了计算**（未计算 `240 mL`），假设初始水温 `45.0 °C`、室温与干粉温度 `20.0 °C`、倒水后初始瓶壁温度分别为 `32.5 °C`（`42 g` PPSU 瓶）和 `27.0 °C`（`145 g` 玻璃瓶）、内壁强制对流换热系数恒为 `360 W/(m²·K)`、外壁自然/热风换热系数恒为 `14 / 48 W/(m²·K)`。在此特定假设下：
- 无加热 `120 s` 模拟奶芯温度：`42.19 °C`（PPSU）与 `40.68 °C`（玻璃）；
- `240 W` 热风比例控制 `120 s` 模拟奶芯温度：`43.37 °C`（PPSU）与 `42.36 °C`（玻璃，此时模拟玻璃外壁温度 `T_w` 为 `43.75 °C`，较奶芯高 `+1.39 °C`，`60 s` 时外壁 `42.63 °C` 较奶芯 `41.82 °C` 高 `+0.81 °C`）。
该子模型未耦合三维温度场自然对流，也未经过真机热电偶标定。

### Q19：汇总表 `comparative_regimes_summary.csv` 中的 `mass_conservation_err_pct = 0.0` 代表什么？
**数值含义**：代表在单次模拟内部，终态未溶解拉格朗日包裹总质量 `sum(mp)` 与三维欧拉网格溶解溶质积分质量 `sum(C) * cell_vol` 之和，与初始投入总粉量 `m_powder_total` 的相对偏差在四舍五入至小数点后 6 位时为 `0.000000%`。这验证了内部离散源项注入与迎风通量格式的**代数质量守恒性**，但**不代表**模型参数对真实物理溶解速率的实验准确性验证。

### Q20：别人运行 `python3 code/simulate_tilted_milk_shaker.py` 能否得到完全一模一样的数字？
**复现性边界说明**：脚本固定了随机数生成器 `np.random.default_rng(42)`，无外部随机输入。在同一台机器与相同 Python / NumPy / SciPy / SuperLU 环境下可确定性重现；但由于三维稀疏矩阵 LU 分解与浮点归约顺序在不同 CPU 架构（如 Apple Silicon ARM64 vs x86_64）或不同科学计算库版本间可能存在微小浮点舍入差异，**跨平台逐位一致性尚未经多环境实跑比对验证**。

### Q21：为什么仓库要明确披露研发团队与佛山市一刻间厨房电器有限公司的利益关联（COI）？
**回答**：因为本项目的参考原型 YKJ-025 系佛山市一刻间厨房电器有限公司（旗下品牌“一刻间 oneqbaby”）的市售产品，且代码与预印本由该公司研发实验室撰写。公开披露厂商归属、设置等转速 `0°` 对照、开放全部源码并主动列出网格非单调差异与物理局限，是开放科学存档（Zenodo / GitHub）防止隐性商业偏倚的基本学术规范。

### Q22：Zenodo 上的预印本（DOI: 10.5281/zenodo.25746796）是否属于同行评议学术期刊论文？
**回答**：**不是。** Zenodo 是开放获取数字存档库（Open Repository），不进行学术同行评议（Non-peer-reviewed）。预印本 DOI [`10.5281/zenodo.25746796`](https://doi.org/10.5281/zenodo.25746796) 已在 DataCite 公共元数据注册并公开解析至 Zenodo 记录，用于提供公开时间戳与可溯源版本引用，但**不代表论文经过了学术期刊同行审稿，亦不代表完成了实测或临床验证**。

---

## 模块四：拟议物理复测方案、空置榜单与隐私安全规范（Q23–Q30）

### Q23：仓库中的“10 分钟厨房复测方案”和“100 目筛网 + 1:1 泡沫标尺卡”是否已经产出了实测排行榜数据？
**回答**：**尚未产出。** [`protocol/Wet_Lab_and_Kitchen_ReTest_SOP.md`](../protocol/Wet_Lab_and_Kitchen_ReTest_SOP.md) 是为后续实验室与社区外部核验设计的**拟议实验规程（Proposed Protocol）**；[`leaderboard/formula_compatibility_matrix.csv`](../leaderboard/formula_compatibility_matrix.csv) 当前**仅保留字段表头，包含 0 条预填品牌实测结果**，绝不将数值模拟预测伪装成市售奶粉实测数据。

### Q24：如果参与拟议的桌面物理复测，测试摇出来的奶液可以给宝宝喝吗？
**严正安全警告**：**绝对不可以！测试样液必须 100% 倒掉丢弃，严禁供婴儿饮用！** 物理测试过程中使用的不锈钢滤网、电子秤容器、外置温度探针、剪裁纸质标尺及敞口倾倒操作均不符合婴幼儿食品无菌卫生要求，存在微生物与异物污染风险。

### Q25：向本仓库提交 GitHub Issue 复测记录时，有哪些隐私合规红线？
**隐私红线**：**严禁上传或填写任何涉及婴儿或家庭成员的个人身份信息（PII）与健康医疗信息（PHI）**——包括但不限于婴儿姓名/昵称、面部或身体照片、出生日期、精确月龄、体重、吐奶/胀气/排便等症状描述或就医记录。Issue 仅接受纯桌面器物测试参数（市售奶粉公开品名、水量、水温、筛网称重读数、标尺液面微距器物照）。

### Q26 (EN): Are the numbers in OpenMilkMix-Bench empirical wet-lab measurements or in-silico model predictions?
**Answer**: Every quantitative metric in OpenMilkMix-Bench v1.0 is strictly an **in-silico computer simulation prediction** generated under idealized cylindrical boundary conditions (`D_in = 60.0 mm`, `T_0 = 45.0 °C`, `200 rpm`, `0.50 Hz`, `20×20×28` staircased Cartesian grid). No clinical infant feeding trials or multi-brand wet-lab gravimetric benchmarks have been completed yet, and the `grid_independence` check exhibits `11.1%–25.2%` non-monotonic velocity sensitivity between `20×20×28` and `24×24×34` grids.

### Q27 (EN): Under matched fill volumes, what does the in-silico model predict for 30° inclined bidirectional oscillation vs. 0° vertical oscillation?
**Answer (In-silico predictions at equal `200 rpm`, `0.50 Hz`)**:
- At **`160 mL`**: Predicted bulk axial RMS velocity increases `3.04×` (`24.6 mm/s` vs `8.1 mm/s`), low-shear dead-zone fraction decreases from `5.17%` to `1.98%`, and `60 s` dissolved solids increase from `83.13%` to `96.20%` (`Type-A`, `t95`: `54.0 s` vs `96.0 s`) and from `74.40%` to `87.46%` (`Type-B`).
- At **`240 mL`**: Predicted bulk axial RMS velocity increases `2.82×` (`18.9 mm/s` vs `6.7 mm/s`), and `60 s` dissolved solids increase from `68.00%` to `95.11%` (`Type-A`, `+27.11` percentage points) and from `58.21%` to `86.14%` (`Type-B`, `+27.93` percentage points).

### Q28 (EN): Does this repository or JAMA Network Open (2026, PMID: 41885859) prove clinical anti-colic or anti-flatulence benefits?
**Answer**: **No.** The model only predicts an idealized equivalent free-surface foam-layer thickness (`0.68 mm` at `160 mL` and `0.77 mm` at `240 mL` for `30°` bidirectional swirl vs. `22.35 mm` in a reduced-order `30 s` manual-shaking surrogate). Furthermore, Liu et al. (*JAMA Network Open*, 2026, `DOI: 10.1001/jamanetworkopen.2026.3749`, PMID: `41885859`) compared bottom-vented vs. nipple-vented feeding bottles—finding **no significant difference** in its primary outcome for 0–90-day infants (with 61–90-day subgroup results being exploratory post-hoc)—and did **not** test milk shakers or establish clinical causality for shaking foam.

### Q29 (EN): Can the 45.0 °C modeling water temperature be used as infant feeding safety advice?
**Answer**: **No.** `45.0 °C` is solely a fluid/thermal simulation boundary parameter. Real infant formula preparation must follow the formula manufacturer's label and official health guidance such as **CDC [*Infant Formula Preparation and Storage*](https://www.cdc.gov/infant-toddler-nutrition/formula-feeding/preparation-and-storage.html)** (which notes extra *Cronobacter* precautions using water `≥ 158 °F / 70 °C` for infants `< 2 months`, premature, or immunocompromised, followed by rapid cooling to safe feeding temperature). Benchtop test samples must **never** be fed to infants.

### Q30 (EN): How does the static web explorer (`docs/index.html`) relate to the Python simulation code?
**Answer**: `docs/index.html` is a **static precomputed lookup table viewer** (not a live browser CFD solver). It retrieves exact discrete precomputed rows from `data/comparative_regimes_summary.csv` (`16` runs at `160/240 mL`), `data/tilt_angle_parametric_sweep.csv` (`10` discrete angles `0°–50°` combining `160 mL` Type-B dissolution, `120 mL` shallow-end Froude number, and `240 mL` neck clearance), and `data/simulation_diagnostics.json` (`160 mL` two-node lumped thermal ODE outputs), with zero interpolated angle or temperature values.
