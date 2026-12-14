# HVAC 几何模型结构信息

> 源目录：本地 CAD 数据目录（23 个几何文件，只读检查，未修改原始文件；公开版本已脱敏路径）
> 生成依据：文件头/STEP 实体图解析 + Gmsh/OpenCASCADE 导入测量 + COMSOL 6.4 CAD Import 导入测量。

## 1. 总体概况与坐标约定

- 文件总数：**23**，合计 **4.69 GB**
- 格式分布：CATPART 10 个 / 3120.5 MB；IGS 3 个 / 160.5 MB；SLDPRT 2 个 / 516.8 MB；STP 8 个 / 894.9 MB
- 长度单位：**mm**（STEP AP242/AP214 与 IGES 头部均为毫米；COMSOL 内部 m 已换算为 mm）
- 坐标约定：所有包围盒按 `[xmin, ymin, zmin, xmax, ymax, zmax]`（mm）；多个 STEP/CATPart 文件共享同一装配全局坐标系（mm）：已通过 keti.stp tag10=bufenketi.stp、fengmen.stp tag4/5≈fengmen_remesh_shapes.stp、fengmen.stp tag31/32=PRD_BYD_p7_AllCATPart.stp、问题风门.stp 子实体与 fengmen.stp 体积/位置对应等交叉验证。
- 重要提示：OCC/Gmsh 对 NURBS 曲面包围盒可能偏保守（取控制点外包），COMSOL 对 CAD 做修复后的包围盒会略小；两者不一致时报告中并列或注明来源。

## 2. 逻辑结构层级

```text
BYD p7 HVAC 几何资料
├─ 全机 / 总成级 CATIA 原始装配（native .CATPart）
│  ├─ PRD_BYD_p7__HTH_20230906_AllCATPart.CATPart   734 MB，全总成原始装配
│  ├─ kongtiazhengji.CATPart                       359 MB，空调总成
│  ├─ casing.CATPart                               600 MB，casing
│  └─ Delete the blower.CATPart                    580 MB，删除鼓风机后的 casing
├─ 壳体组件 keti / housing
│  ├─ keti.{CATPart,stp,SLDPRT}                    主壳体；STEP 为 14 个实体
│  ├─ bufenketi.{CATPart,stp,igs}                  部分壳体；STEP 1 个实体，IGES 为纯曲面
│  ├─ wentiketi.{CATPart,stp}                      问题壳体版本；STP 与 bufenketi.stp 几何相同
│  └─ Geom.{stp,igs}                               Distribution housing Middle + Divider Wall Left
├─ 风门组件 fengmen / damper
│  ├─ fengmen.{CATPart,stp,SLDPRT}                 风门总成；STEP 为 77 个实体
│  ├─ fengmen_remesh_shapes.stp                    2 个重网格化风门实体
│  ├─ 问题风门.{stp,igs}                            问题风门子装配（4 个子产品）
│  ├─ wentifengmen.CATPart                         问题风门 CATIA 原生文件（6 个导入对象子集）
│  ├─ zhixingqi.CATPart                            文件名“执行器”，实际几何与 fengmen.CATPart 相同
│  └─ PRD_BYD_p7_AllCATPart.stp                    2 个风门小实体（匹配 fengmen.stp #31/#32）
└─ （无独立执行器：zhixingqi.CATPart 实测为上述风门/执行机构子总成的重复文件）
```

## 3. 文件清单与可读性总览

| 文件 | 类别 | 大小 | 格式/结构 | Gmsh | COMSOL | 关键几何量（优先取成功导入结果） |
|---|---|---:|---|---|---|---|
| `Delete the blower.CATPart` | full_assembly | 579.8 MB | CATPart | — | ⏳ | COMSOL 导入 >38 分钟未完成（已中止） |
| `Geom.igs` | housing_keti | 41.7 MB | IGS | ✅ | — | Gmsh 体数 1/1；体积合计 577.1 cm³；Gmsh 尺寸 487.8 × 177.2 × 769.1 mm |
| `Geom.stp` | housing_keti | 30.4 MB | STEP AUTOMOTIVE_DESIGN (AP214)，2 实体 | ❌ | ✅ | 域/边界/边/点 4/9241/23568/14362；尺寸 303.3 × 182.0 × 407.9 mm |
| `PRD_BYD_p7_AllCATPart.stp` | damper_fengmen | 10.6 MB | STEP CONFIG_CONTROL_DESIGN，2 实体 | ✅ | — | Gmsh 体数 2/2；体积合计 46.3 cm³；Gmsh 尺寸 73.0 × 239.9 × 75.7 mm |
| `PRD_BYD_p7__HTH_20230906_AllCATPart.CATPart` | full_assembly | 733.8 MB | CATPart | — | ⏳ | COMSOL 导入 >38 分钟未完成（已中止） |
| `bufenketi.CATPart` | housing_keti | 18.6 MB | CATPart | — | ✅ | 体积 481.0 cm³；面积 5140.1 cm²；域/边界/边/点 1/10684/26331/17263；尺寸 293.5 × 177.2 × 407.9 mm |
| `bufenketi.igs` | housing_keti | 58.0 MB | IGS | ✅ | — | Gmsh 体数 0/0；Gmsh 尺寸 293.5 × 232.1 × 407.9 mm |
| `bufenketi.stp` | housing_keti | 33.8 MB | STEP AP242，1 实体 | ✅ | — | Gmsh 体数 1/1；体积合计 480.8 cm³；Gmsh 尺寸 300.4 × 232.1 × 407.9 mm |
| `casing.CATPart` | full_assembly | 599.9 MB | CATPart | — | ❌ | COMSOL 导入失败（Form Union 布尔合并失败，见下） |
| `fengmen.CATPart` | damper_fengmen | 194.7 MB | CATPart | — | ✅ | 体积 1346.1 cm³；面积 10971.0 cm²；域/边界/边/点 343/100494/281437/184982；尺寸 447.6 × 746.7 × 352.4 mm |
| `fengmen.SLDPRT` | damper_fengmen | 249.7 MB | SLDPRT | — | — | SolidWorks 原生，无可用内核读数 |
| `fengmen.stp` | damper_fengmen | 367.8 MB | STEP AP242，77 实体 | ✅ | — | Gmsh 体数 77/77；体积合计 1349.6 cm³；Gmsh 尺寸 489.8 × 769.3 × 415.2 mm |
| `fengmen_remesh_shapes.stp` | damper_fengmen | 11.0 MB | STEP CONFIG_CONTROL_DESIGN，2 实体 | ✅ | — | Gmsh 体数 2/2；体积合计 55.4 cm³；Gmsh 尺寸 276.6 × 232.4 × 110.6 mm |
| `keti.CATPart` | housing_keti | 196.4 MB | CATPart | — | ❌ | COMSOL 导入失败（Form Union 布尔合并失败，见下） |
| `keti.SLDPRT` | housing_keti | 267.1 MB | SLDPRT | — | — | SolidWorks 原生，无可用内核读数 |
| `keti.stp` | housing_keti | 367.9 MB | STEP AP242，14 实体 | ✅ | — | Gmsh 体数 13/14；体积合计 3536.4 cm³；Gmsh 尺寸 444.4 × 786.1 × 469.4 mm |
| `kongtiazhengji.CATPart` | full_assembly | 359.4 MB | CATPart | — | ❌ | COMSOL 导入失败（Form Union 布尔合并失败，见下） |
| `wentifengmen.CATPart` | damper_fengmen | 47.1 MB | CATPart | — | ✅ | 体积 134.8 cm³；面积 1392.6 cm²；域/边界/边/点 8/28656/80508/52788；尺寸 328.4 × 597.1 × 281.6 mm |
| `wentiketi.CATPart` | housing_keti | 196.4 MB | CATPart | — | ❌ | COMSOL 导入失败（Form Union 布尔合并失败，见下） |
| `wentiketi.stp` | housing_keti | 33.8 MB | STEP AP242，1 实体 | ✅ | — | Gmsh 体数 1/1；体积合计 480.8 cm³；Gmsh 尺寸 300.4 × 232.1 × 407.9 mm |
| `zhixingqi.CATPart` | damper_fengmen | 194.3 MB | CATPart | — | ✅ | 体积 1346.1 cm³；面积 10971.0 cm²；域/边界/边/点 343/100494/281437/184982；尺寸 447.6 × 746.7 × 352.4 mm |
| `问题风门.igs` | damper_fengmen | 60.8 MB | IGS | — | — | Gmsh 崩溃 / COMSOL 导入失败；仅有 IGES 目录统计 |
| `问题风门.stp` | damper_fengmen | 39.7 MB | STEP AUTOMOTIVE_DESIGN (AP214)，919 实体 | ✅ | — | Gmsh 体数 5/1227；体积合计 59.1 cm³；Gmsh 尺寸 329.0 × 541.2 × 190.2 mm |

图例：✅ 成功；❌ 失败/报错；— 未运行或不适用。

## 4. 关键模型结构详情

### 4.1 壳体（keti / bufenketi / wentiketi / Geom）

- **`keti.stp`**（主壳体 STEP，367.9 MB）：14 个 `MANIFOLD_SOLID_BREP` 实体，92,966 个面、235,496 条边、146,902 个顶点；Gmsh 导入得到 14 个体（其中 13 个正体积），正体积合计 **3,536,420.9 mm³**；包围盒 `[390.1, -192.2, 129.9, 834.5, 593.9, 599.3]`，尺寸 444.4 × 786.1 × 469.4 mm。

| 实体 tag | 体积 (mm³) | 尺寸 dx×dy×dz (mm) | 中心 (mm) | 备注 |
|---:|---:|---|---|---|
| 5 | 785,788.7 | 325.8 × 739.4 × 400.4 | (517.6, 145.4, 299.9) |  |
| 4 | 631,395.8 | 307.9 × 764.3 × 222.6 | (522.0, 253.0, 425.6) |  |
| 9 | 549,925.1 | 333.9 × 173.4 × 403.4 | (664.7, 130.0, 400.7) |  |
| 10 | 480,837.4 | 300.4 × 232.1 × 407.9 | (650.8, 25.8, 387.0) | = bufenketi.stp / wentiketi.stp（体积 480837.4） |
| 1 | 358,895.1 | 298.6 × 266.4 × 142.5 | (531.5, 470.3, 531.7) |  |
| 2 | 226,745.9 | 315.0 × 169.9 × 141.0 | (572.5, 296.6, 526.7) |  |
| 11 | 217,903.5 | 265.9 × 100.6 × 295.7 | (676.8, -33.2, 331.2) |  |
| 12 | 196,876.1 | 265.9 × 92.7 × 293.2 | (676.0, 82.6, 327.2) |  |
| 6 | 185,975.3 | 268.6 × 674.7 × 114.5 | (493.4, 246.4, 369.2) |  |
| 7 | 158,509.2 | 61.3 × 213.6 × 253.3 | (440.6, -92.1, 293.1) |  |
| 14 | 106,546.7 | 277.5 × 175.9 × 196.0 | (680.7, 241.3, 387.7) |  |
| 3 | 74,119.0 | 226.4 × 213.0 × 104.8 | (559.1, 426.1, 436.5) |  |
| 13 | 65,124.5 | 98.2 × 204.9 × 112.4 | (785.2, 24.2, 221.5) |  |
| 8 | -502,221.5 | 333.9 × 174.2 × 409.6 | (668.4, -79.5, 404.1) | 负体积：壳面法向/空腔方向异常 |

- **`bufenketi.stp` / `wentiketi.stp`**：单实体，10,763 个面、26,614 条边、17,467 个顶点；Gmsh 体积 **480,837.4 mm³**，包围盒（OCC 保守）`[506.1, -78.6, 166.5, 806.5, 153.5, 574.5]`。两者仅 12 字节头部差异（`FILE_NAME`/时间戳），几何载荷完全相同；该单实体与 `keti.stp` 的 **tag 10** 完全一致。
- **`bufenketi.igs`**：纯曲面模型（10,763 个 TrimmedSurface，0 个实体域），Gmsh 导入 10,763 个面、57,843 条曲线、53,251 个点；包围盒 `[506.6, -78.6, 166.5, 800.1, 153.4, 574.4]`。
- **`bufenketi.CATPart`**（COMSOL）：1 个域、10,684 个边界、26,331 条边、17,263 个顶点；体积 **480,952.6 mm³**、表面积 **514,007.8 mm²**；包围盒 `[506.6, -78.6, 166.5, 800.1, 98.5, 574.4]`，尺寸 293.5 × 177.2 × 407.9 mm（与 STP 体积差 0.024%，但 y/x 上界略有差异，属导出/修复版本差异）。

- **`Geom.stp`**（2 个产品、2 个实体）：
  - `Distribution housing Middle (PRT_TB85709_001.1)`：1 个实体，6,875 面、17,572 边、10,729 顶点
  - `Divider Wall Left (PRT_TB85714_001.1)`：1 个实体，2,260 面、5,915 边、3,674 顶点
  - COMSOL 6.4 导入成功：4 个域、9,241 边界、23,568 边、14,362 顶点、3 个有限空腔；包围盒 `[506.6, -83.5, 166.5, 809.9, 98.5, 574.5]`，尺寸 303.3 × 182.0 × 407.9 mm。Gmsh/OCC 导入失败：`Could not fix wire in surface 3974`。
- **`Geom.igs`**（IGES）：Gmsh 导入为 1 个合并体 `T_TB8570(0)`，体积 **577,147.4 mm³**、表面积 584,491.7 mm²，6,868 个面、18,160 条曲线、10,903 个点；包围盒 `[506.6, -78.6, -194.7, 994.4, 98.6, 574.4]`，尺寸 487.8 × 177.2 × 769.1 mm。COMSOL 6.4 导入失败（未导入几何）。其包围盒显著大于 `Geom.stp`/其它壳体文件（x 到 994、z 到 -195），不能直接当作同版几何使用。

### 4.2 风门（fengmen / fengmen_remesh_shapes / 问题风门 / PRD_BYD_p7_AllCATPart.stp）

- **`fengmen.stp`**（风门总成 STEP，367.8 MB）：77 个实体、112,746 面、309,687 边、200,985 顶点；Gmsh 得到 77 个全部正体积实体，体积合计 **1,349,619.9 mm³**；包围盒 `[348.7, -183.6, 198.1, 838.5, 585.8, 613.3]`，尺寸 489.8 × 769.3 × 415.2 mm。
  - 77 个实体中，**11 个实体体积同为 43,276.3 mm³**（同型门板/叶片类零件，姿态不同）。
  - 最大实体：tag 73，体积 121,392.6 mm³，尺寸 71.3 × 270.4 × 255.4 mm。
  - tag 4（29,258.0 mm³）与 tag 5（26,905.8 mm³）分别对应 `fengmen_remesh_shapes.stp` 的 2 个重网格实体。
  - tag 30（28,907.0 mm³）、tag 31（23,618.4 mm³）、tag 32（23,040.5 mm³）、tag 75（3,308.8 mm³）与 `问题风门.stp` / `PRD_BYD_p7_AllCATPart.stp` 的实体对应。

最大前 10 个体（完整 77 个体见 `geometry_bodies.csv`）：

| 实体 tag | 体积 (mm³) | 尺寸 dx×dy×dz (mm) | 中心 (mm) |
|---:|---:|---|---|
| 73 | 121,392.6 | 71.3 × 270.4 × 255.4 | (524.8, 21.7, 340.9) |
| 45 | 43,276.3 | 79.5 × 25.8 × 68.8 | (543.9, 184.5, 476.6) |
| 37 | 43,276.3 | 77.2 × 25.8 × 51.3 | (693.3, 191.1, 395.7) |
| 44 | 43,276.3 | 69.3 × 25.8 × 79.0 | (746.7, -98.7, 293.0) |
| 47 | 43,276.3 | 82.9 × 25.8 × 61.1 | (651.8, 187.6, 472.2) |
| 38 | 43,276.3 | 64.5 × 25.8 × 81.9 | (568.8, 177.0, 262.8) |
| 39 | 43,276.3 | 67.6 × 25.8 × 80.3 | (746.0, 141.6, 318.9) |
| 46 | 43,276.3 | 81.6 × 25.8 × 54.9 | (613.8, -135.2, 478.4) |
| 41 | 43,276.3 | 72.3 × 25.8 × 76.2 | (738.5, -139.2, 373.9) |
| 7 | 43,276.3 | 61.9 × 25.8 × 82.6 | (559.6, 248.0, 493.1) |

- **`fengmen_remesh_shapes.stp`**：2 个实体、2,448 面、5,946 曲线、3,325 点；体积分别为 29,267.9 mm³ 与 26,085.8 mm³（合计 55,353.7 mm³）；包围盒 `[369.0, 266.4, 502.7, 645.6, 498.8, 613.3]`。
  - 体积/位置对应：tag 1 ↔ `fengmen.stp` tag 4（29,258.0 → 29,267.9 mm³，差 0.03%）；tag 2 ↔ `fengmen.stp` tag 5（26,905.8 → 26,085.8 mm³，差 3.0%）。

- **`问题风门.stp`**（问题风门子装配 STEP，39.7 MB）：
  - STEP 装配树：根产品 `问题风门`，4 个子产品（NEXT_ASSEMBLY_USAGE_OCCURRENCE ×4）：
    1. `Left Intake Door.2 / UNIVERSAL FLAP - HARD CONPONENT`：634 个 MANIFOLD_SOLID_BREP + 23 个 BREP_WITH_VOIDS + 10 个 SHELL_BASED_SURFACE_MODEL = **667 个体**
    2. `Middle Intake Door.1 / UNIVERSAL FLAP - HARD CONPONENT`：283 + 7 = **290 个体**
    3. `UNIVERSAL FLAP-HARD CONPONENT`：**1 个实体**
    4. `PartBodySolid.1 (PRT_T297019_001.1)`：**1 个实体**
  - 原始 STEP 合计：**919** 个 `MANIFOLD_SOLID_BREP` + **30** 个 `BREP_WITH_VOIDS` + **10** 个 `SHELL_BASED_SURFACE_MODEL` = **959 个 brep/壳对象**；面实体 14,053 个（`ADVANCED_FACE` 8,790 + `FACE_SURFACE` 5,263）、32,989 条边、21,595 个顶点；1,092 个 CLOSED_SHELL。
  - Gmsh/OCC 导入：仅得到 8,790 个面（疑似只处理了 ADVANCED_FACE，未处理 5,263 个 FACE_SURFACE），生成 1227 个壳/体，其中仅 5 个正体积（合计 59,114.3 mm³），其余为 0 体积退化壳；包围盒 `[467.9, -53.8, 372.8, 796.9, 487.3, 563.0]`。
  - 可按体积对应的有效实体：Middle Intake Door 26,910.4 mm³；Universal Flap 28,895.2 mm³；PartBodySolid.1 3,262.8 mm³（另有一个 45.9 mm³ 小体）。
  - 结论：`问题风门.stp` 中 Left/Middle Intake Door 被拆成数百个薄壳/退化体，Gmsh 结果不可作为干净实体使用；建议用 `fengmen_remesh_shapes.stp`（对应的重网格门板）或 CATIA 修复后的 CATPart。
  - 兼容性：`问题风门.igs` Gmsh/OCC 触发 access violation 崩溃、COMSOL 导入失败（未导入几何）；`问题风门.stp` COMSOL readstep 超过 7 分钟未完成（测试中止）。
- **`wentifengmen.CATPart`**（47.1 MB，问题风门 CATIA 原生）：COMSOL 导入成功但提示“导入几何包含错误”：8 个域、28,656 边界、80,508 边、52,788 顶点，体积 134,813.8 mm³、表面积 139,257.0 mm²，包围盒 `[467.9, -98.4, 280.8, 796.3, 498.8, 562.4]`；导入对象 6 个：Left Intake Door、Middle Intake Door、3 个 UNIVERSAL FLAP（TC00175 / TC14125 / TC00183）以及 PartBody (T297019)。

- **`PRD_BYD_p7_AllCATPart.stp`**（2 个实体，10.6 MB）：2,755 面、6,710 曲线、3,753 点；体积 23,559.1 mm³ 与 22,778.7 mm³（合计 46,337.7 mm³）；包围盒 `[697.1, -98.5, 272.8, 770.1, 141.4, 348.4]`，尺寸 73.0 × 239.9 × 75.7 mm。
  - 实体 1 对应 `fengmen.stp` tag 31（23,618.4 mm³，0.25% 差）；实体 2 对应 `fengmen.stp` tag 32（23,040.5 mm³，1.1% 差）；包围盒位置一致，是风门总成中的 2 个门板实体。

### 4.3 原生 CATIA 文件（COMSOL 6.4 导入）

| 文件 | 大小 | COMSOL 结果 | 域 | 边界 | 边 | 顶点 | 体积 (mm³) | 表面积 (mm²) | 包围盒 (mm) | 备注 |
|---|---:|---|---:|---:|---:|---:|---:|---:|---|---|
| `Delete the blower.CATPart` | 579.8 MB | ⏳ 超时中止 | — | — | — | — | — | — | — | COMSOL 原生 CATIA 导入运行约 38 分钟未完成，已中止；无可用域/尺寸读数 |
| `PRD_BYD_p7__HTH_20230906_AllCATPart.CATPart` | 733.8 MB | ⏳ 超时中止 | — | — | — | — | — | — | — | COMSOL 原生 CATIA 导入运行约 38 分钟未完成，已中止；无可用域/尺寸读数 |
| `bufenketi.CATPart` | 18.6 MB | ✅ | 1 | 10684 | 26331 | 17263 | 480,953 | 514,008 | `[506.6, -78.6, 166.5, 800.1, 98.5, 574.4]` | 导入对象 1 个 |
| `casing.CATPart` | 599.9 MB | ❌ | — | — | — | — | — | — | — | com.comsol.util.exceptions.FlException: Exception: com.comsol.util.exceptions.FlException: 布尔几何操作失败。 Messages: 在“几何 1”中构建“形成联合体”时出错： 布尔几何操作失败。  |
| `fengmen.CATPart` | 194.7 MB | ✅ | 343 | 100494 | 281437 | 184982 | 1,346,074 | 1,097,103 | `[348.7, -181.5, 210.0, 796.3, 565.2, 562.4]` | 导入对象 75 个；导入几何包含错误。 |
| `keti.CATPart` | 196.4 MB | ❌ | — | — | — | — | — | — | — | com.comsol.util.exceptions.FlException: Exception: com.comsol.util.exceptions.FlException: 布尔几何操作失败。 Messages: 在“几何 1”中构建“形成联合体”时出错： 布尔几何操作失败。  |
| `kongtiazhengji.CATPart` | 359.4 MB | ❌ | — | — | — | — | — | — | — | com.comsol.util.exceptions.FlException: Exception: com.comsol.util.exceptions.FlException: 布尔几何操作失败。 Messages: 在“几何 1”中构建“形成联合体”时出错： 布尔几何操作失败。  |
| `wentifengmen.CATPart` | 47.1 MB | ✅ | 8 | 28656 | 80508 | 52788 | 134,814 | 139,257 | `[467.9, -98.4, 280.8, 796.3, 498.8, 562.4]` | 导入对象 6 个；导入几何包含错误。 |
| `wentiketi.CATPart` | 196.4 MB | ❌ | — | — | — | — | — | — | — | com.comsol.util.exceptions.FlException: Exception: com.comsol.util.exceptions.FlException: 布尔几何操作失败。 Messages: 在“几何 1”中构建“形成联合体”时出错： 布尔几何操作失败。  |
| `zhixingqi.CATPart` | 194.3 MB | ✅ | 343 | 100494 | 281437 | 184982 | 1,346,074 | 1,097,103 | `[348.7, -181.5, 210.0, 796.3, 565.2, 562.4]` | 导入对象 75 个；导入几何包含错误。 |

> CATPart 失败说明：`casing`、`keti`、`kongtiazhengji`、`wentiketi` 等失败项的共同报错都是“在几何 1 中构建**形成联合体**时出错：布尔几何操作失败”。这是 COMSOL 在读取 CATIA 装配后自动执行 Form Union（`fin.action=union`）时的布尔合并失败，并不等于文件完全不可读；可在 COMSOL 中改为 `fin.action=assembly`（或关闭自动修复/在 CATIA 中拆分）后再试。

**原生 CATPart 的重要发现：** `fengmen.CATPart` 与 `zhixingqi.CATPart` 的 COMSOL 导入结果**逐项完全一致**（343 个域、100,494 边界、281,437 边、184,982 顶点、5 个有限空腔、包围盒 `[348.7, -181.5, 210.0, 796.3, 565.2, 562.4]`、体积 1,346,073.9 mm³、表面积 1,097,103.3 mm²、75 个导入对象），尽管两个文件字节大小/哈希不同；它们与 `fengmen.stp` 总容积 1,349,619.9 mm³ 仅差 0.26%，应视为同一“风门/风道门板 + 执行机构”子总成的不同文件。`wentifengmen.CATPart` 是其中 6 个对象的较小子集（8 域、28,656 边界、体积 134,813.8 mm³）。

75 个导入对象包含（名称节选，完整列表见 `catpart_objects.csv`）：AirIntake_CAM、GearRack_Lever、RecirculatingAir_GEAR、Left/Middle Intake Door、多个 UNIVERSAL_FLAP / SMART_FLAP（TC00139/TC00168/TC00175/TC14125/TC00183/TC14190/TC14210/T772554/T772564/T772566/T772572/T772575/T772602 等）、Hot_Door_Right、Defrost_Door_Lever、VENT_RIGHT、Rear_Mix_Door_Left/Right_Lever、GearFoot_Door_Right、ACTUATOR_MOUNT_Lin_STEPPER_4X16_SCREW 螺钉、Evaporator_Pipe_Outlet/TXV_NEW、HEATER_IN/HEATER_OUT_PIPE、IC/TXV 管路接头、EVAPORATOR_FOAM、TXV_foam、PartBody 等。

## 5. 跨文件对应关系与重复项

| 关系 | 说明 |
|---|---|
| `bufenketi.stp` ↔ `wentiketi.stp` | 文件大小、实体/面/边/点、体积、包围盒完全相同；仅 12 字节头部差异（原始导出文件名与时间戳）→ 同一几何的两次导出。 |
| `keti.stp` tag 10 ↔ `bufenketi.stp`/`wentiketi.stp` | 体积 480,837.4 mm³、包围盒 `[506.1,-78.6,166.5,806.5,153.5,574.5]` 完全一致 → bufenketi 是 keti 中的一个壳体实体。 |
| `bufenketi.igs` ↔ `bufenketi.stp` | 均为 10,763 个面（TrimmedSurface vs ADVANCED_FACE），但 IGES 是无体积纯曲面模型；可作为同一组件的曲面表示。 |
| `fengmen_remesh_shapes.stp` ↔ `fengmen.stp` tag 4/5 | 2 个实体分别对应 tag 4 与 tag 5（体积/包围盒接近，重网格后体积差 0.03% 与 3.0%）→ 是风门总成中 2 个门板的重网格化版本。 |
| `PRD_BYD_p7_AllCATPart.stp` ↔ `fengmen.stp` tag 31/32 | 2 个实体体积/位置与 fengmen 的 tag 31/32 对应（差 0.25%/1.1%）。 |
| `问题风门.stp` ↔ `fengmen.stp` | 子产品 Middle Intake Door（26,910.4 mm³）≈ fengmen tag 5（26,905.8 mm³）；Universal Flap（28,895.2 mm³）≈ fengmen tag 30（28,907.0 mm³）；PartBodySolid.1（3,262.8 mm³）≈ fengmen tag 75（3,308.8 mm³）→ 不同开闭姿态/版本的同批风门组件。 |
| `fengmen.CATPart` ↔ `zhixingqi.CATPart` | 两个文件字节不同，但 COMSOL 导入的 343 域/100,494 边界/281,437 边/184,982 顶点、包围盒、体积 1,346,073.9 mm³、表面积 1,097,103.3 mm²、75 个对象名完全一致 → 同一风门/风道子总成的重复文件（zhixingqi 名称具有误导性）。 |
| `fengmen.CATPart` / `zhixingqi.CATPart` ↔ `fengmen.stp` | CATPart 总体积 1,346,073.9 mm³ 与 STEP 总容积 1,349,619.9 mm³ 相差 0.26%，包围盒接近；STEP 为 77 个实体、CATPart 为 75 个导入对象/343 个域（含内部空腔拆分）→ 同一子总成的不同格式表示。 |
| `wentifengmen.CATPart` ↔ `问题风门.stp` | wentifengmen.CATPart 导入对象 6 个：Left/Middle Intake Door、3 个 UNIVERSAL FLAP（TC00175/TC14125/TC00183）、PartBody (T297019)，是问题风门相关部件在 CATIA 原生文件中的一个较干净子集（8 域、体积 134,813.8 mm³）。 |
| 共享坐标系 | 上述精确体积/位置匹配说明 STEP/CATPart 使用同一装配全局坐标系（mm）。可以按包围盒/中心直接叠加比较；`Geom.igs` 例外（包围盒差异大）。 |

### 5.1 关键质量/兼容性备注

| 文件 | 备注 |
|---|---|
| `Delete the blower.CATPart` | 580 MB 原生 CATIA 文件（删除鼓风机后的版本）。 COMSOL 6.4 原生 CATIA 导入运行约 38 分钟仍未完成（readcatiav5/几何构建进程活跃、无报错），已中止测试；大体积装配建议在 CATIA 中拆分或导出 STEP，或尝试 fin.action=assembly 重试。 |
| `Geom.igs` | Gmsh 导入为 1 个合并体（名称 T_TB8570(0)），体积 577147.4 mm³；包围盒明显大于 Geom.stp/其它壳体文件（x 到 994、z 到 -195），与 Geom.stp 不可直接视为同版几何；COMSOL 导入失败（未导入几何）。 |
| `Geom.stp` | Gmsh/OCC 导入失败（Could not fix wire in surface 3974）；COMSOL 导入成功，含 2 个导入对象（Distribution housing Middle、Divider Wall Left），但产生 4 个域、3 个有限空腔且测量体积失败（域拓扑被修复拆分）。 |
| `PRD_BYD_p7_AllCATPart.stp` | 2 个实体分别对应 fengmen.stp 的 tag 31（体积 23618.4 mm³，偏差 0.25%）与 tag 32（23040.5 mm³，偏差 1.1%），位置包围盒一致；为风门总成中的 2 个门板实体。 |
| `PRD_BYD_p7__HTH_20230906_AllCATPart.CATPart` | 734 MB 全总成原生 CATIA 装配文件。 COMSOL 6.4 原生 CATIA 导入运行约 38 分钟仍未完成（readcatiav5/几何构建进程活跃、无报错），已中止测试；大体积装配建议在 CATIA 中拆分或导出 STEP，或尝试 fin.action=assembly 重试。 |
| `bufenketi.CATPart` | COMSOL 原生 CATIA 导入：1 个域、10684 个边界；体积 480952.6 mm³、表面积 514007.8 mm²（与 bufenketi.stp 体积 480837.4 mm³ 相差约 0.024%）；包围盒与 STP 在 y/x 上略有不同（版本/内核修复差异）。 COMSOL 6.4 导入成功：1 个域、10684 个边界、1 个导入对象。 |
| `bufenketi.igs` | IGES 表面模型（0 个实体域，10763 个 TrimmedSurface），对应 bufenketi 的曲面集合；Gmsh 导入耗时约 705 秒。 |
| `bufenketi.stp` | 与 wentiketi.stp 仅 12 字节头部差异（文件名/时间戳），几何载荷相同。 实体尺寸与 keti.stp 的 tag 10 完全一致：是 keti.stp 中的一个壳体实体。 |
| `casing.CATPart` | 600 MB 原生 CATIA 壳体。 COMSOL 6.4 读取后在几何 Finalize（默认 Form Union/形成联合体）阶段失败：com.comsol.util.exceptions.FlException: Exception: com.comsol.util.exceptions.FlException: 布尔几何操作失败。 Messages: 在“几何 1”中构建“形成联合体”时出错： 布尔几何操作失败。 ；属布尔合并失败，可尝试 Fin action=assembly 或使用 STEP 版本。 |
| `fengmen.CATPart` | COMSOL 导入结果与 zhixingqi.CATPart 完全一致（343 域、100494 边界、281437 边、184982 点、体积 1346073.9 mm³、75 个导入对象、5 个有限空腔）；与 fengmen.stp 总容积 1349619.9 mm³ 相差仅 0.26%，为同一风门/风道子总成的不同表示。 COMSOL 6.4 导入成功：343 个域、100494 个边界、75 个导入对象；提示：导入几何包含错误。 |
| `fengmen.SLDPRT` | SolidWorks 原生二进制；COMSOL 导入约 24 分钟后在生成几何阶段失败（报错生成的多重体包含非流形边/退化边），SolidWorks COM 自动化不可用；建议使用 fengmen.stp 或 fengmen.CATPart。 |
| `fengmen.stp` | 77 个实体全部有正体积；其中 11 个实体体积同为 43276.3 mm³（重复的门板/叶片类实体，姿态不同）。 tag 4 与 tag 5 分别对应 fengmen_remesh_shapes.stp 的 2 个重网格实体（体积分别相差约 0.03% 与 3.0%）。 tag 30/31/32/75 与 问题风门.stp / PRD_BYD_p7_AllCATPart.stp 中的小实体位置/体积对应。 |
| `fengmen_remesh_shapes.stp` | 2 个实体是 fengmen.stp tag 4（29258.0→29267.9 mm³）与 tag 5（26905.8→26085.8 mm³）的重网格版本。 |
| `keti.CATPart` | 196 MB 原生 CATIA 主壳体。 COMSOL 6.4 读取后在几何 Finalize（默认 Form Union/形成联合体）阶段失败：com.comsol.util.exceptions.FlException: Exception: com.comsol.util.exceptions.FlException: 布尔几何操作失败。 Messages: 在“几何 1”中构建“形成联合体”时出错： 布尔几何操作失败。 ；属布尔合并失败，可尝试 Fin action=assembly 或使用 STEP 版本。 |
| `keti.SLDPRT` | SolidWorks 原生二进制；未做完整解析，建议使用 keti.stp / keti.CATPart。 |
| `keti.stp` | 14 个实体中 13 个正体积，1 个（tag 8）为 -502221.5 mm³（壳面法向/空腔方向导致负体积）；正体积合计 3536420.9 mm³。 tag 10 与 bufenketi.stp / wentiketi.stp 完全一致（体积 480837.4 mm³，同一包围盒）。 |
| `kongtiazhengji.CATPart` | 359 MB 原生 CATIA 空调总成。 COMSOL 6.4 读取后在几何 Finalize（默认 Form Union/形成联合体）阶段失败：com.comsol.util.exceptions.FlException: Exception: com.comsol.util.exceptions.FlException: 布尔几何操作失败。 Messages: 在“几何 1”中构建“形成联合体”时出错： 布尔几何操作失败。 ；属布尔合并失败，可尝试 Fin action=assembly 或使用 STEP 版本。 |
| `wentifengmen.CATPart` | 47 MB 原生 CATIA 问题风门。 COMSOL 6.4 导入成功：8 个域、28656 个边界、6 个导入对象；提示：导入几何包含错误。 |
| `wentiketi.CATPart` | 196 MB 原生 CATIA 问题壳体。 COMSOL 6.4 读取后在几何 Finalize（默认 Form Union/形成联合体）阶段失败：com.comsol.util.exceptions.FlException: Exception: com.comsol.util.exceptions.FlException: 布尔几何操作失败。 Messages: 在“几何 1”中构建“形成联合体”时出错： 布尔几何操作失败。 ；属布尔合并失败，可尝试 Fin action=assembly 或使用 STEP 版本。 |
| `wentiketi.stp` | 与 bufenketi.stp 仅 12 字节头部差异（文件名/时间戳），几何载荷相同。 |
| `zhixingqi.CATPart` | COMSOL 导入结果与 fengmen.CATPart 完全一致（343 域、100494 边界、281437 边、184982 点、体积 1346073.9 mm³、75 个导入对象、5 个有限空腔），尽管文件名是“执行器”，实际是同一风门/风道门板+执行机构子总成；两者文件字节不同但几何等价。 COMSOL 6.4 导入成功：343 个域、100494 个边界、75 个导入对象；提示：导入几何包含错误。 |
| `问题风门.igs` | Gmsh/OCC 导入触发 access violation（进程崩溃）；COMSOL 导入失败（未导入几何）；仅能解析 IGES 目录结构（112439 个目录项，5027 个 TrimmedSurface、6959 个 Shell、7303 个 Face）。 |
| `问题风门.stp` | STEP 含混合面实体：8790 个 ADVANCED_FACE + 5263 个 FACE_SURFACE = 14053 个面；Gmsh/OCC 只导入了 8790 个面（疑似未处理 FACE_SURFACE），产生 1227 个体/壳，其中 1222 个为零体积退化壳，仅 5 个正体积（合计 59114.3 mm³）。 子产品 Left Intake Door / Middle Intake Door 各被拆成数百个壳片（Left 667 体、Middle 290 体），属于问题几何；建议优先使用 fengmen_remesh_shapes.stp 或 CATIA 修复后的版本。 COMSOL 对该 STEP 的 readstep 转换超过 7 分钟未完成（已中止）；问题风门.igs 在 COMSOL 中同样导入失败。 |

## 6. 数据生成模型使用建议

1. **主壳体总成**：优先使用 `keti.stp`（14 个实体、拓扑最完整、结构化 per-body 数据齐全）；如果只需要其中主壳体实体，用 `bufenketi.stp`（1 个实体、480,837.4 mm³）或 `bufenketi.CATPart`（COMSOL 体积 480,952.6 mm³）。
2. **风门总成**：优先使用 `fengmen.stp`（77 个实体，全部正体积，per-body 清单见 CSV）；需要干净的门板几何时用 `fengmen_remesh_shapes.stp`（2 个重网格实体）。
3. **不要直接用 `问题风门.stp`/`.igs` 做自动几何计算**：其 Left/Middle Intake Door 含有数百个碎壳/退化体，且 STEP 混合 `ADVANCED_FACE`/`FACE_SURFACE`，Gmsh 仅能读取一部分面；COMSOL 导入非常慢/失败。仅可用于参考或交给 CATIA 修复。
4. **Distribution housing Middle + Divider Wall Left**：使用 `Geom.stp`（COMSOL 已成功读取 2 个对象）；`Geom.igs` 虽 Gmsh 可读但包围盒/拓扑与 STP 差异大，不建议混用。
5. **SolidWorks 原生 `.SLDPRT`（fengmen/keti）**：当前无可靠读取方式（COMSOL 对 fengmen 约 24 分钟后生成几何失败），建议使用同目录的 `.stp` 版本，不要依赖 SLDPRT。
6. **CATPart 原生文件**：`bufenketi.CATPart`、`wentifengmen.CATPart`、`fengmen.CATPart`/`zhixingqi.CATPart`（两者几何相同）已在 COMSOL 中成功读出；`casing`/`keti`/`kongtiazhengji`/`wentiketi` 在 Form Union 阶段布尔合并失败，可尝试 `fin.action=assembly`；`Delete the blower.CATPart` 与 `PRD_BYD_p7__HTH_20230906_AllCATPart.CATPart` 导入超过 38 分钟未完成（测试中止），建议在 CATIA 中拆装/导出 STEP 或轻量化后再用。
7. **包围盒精度**：Gmsh 的包围盒对 NURBS 曲面偏保守，COMSOL 修复后的包围盒略小；如果数据生成模型对尺寸敏感，请以 COMSOL/实际采样几何或已标定的统一尺度为准，并注意 COMSOL 对空腔/修复可能改变域数（如 Geom.stp 出现 4 域、3 空腔）。

## 7. 生成的结构化数据文件

- `geometry_structure.json`：23 个文件的完整机器可读结构信息（头部元数据、原始 STEP 拓扑计数、Gmsh/COMSOL 测量、装配树、逐文件备注）。
- `geometry_files.csv`：一行一文件的扁平汇总表（便于直接入 DataFrame/数据生成管线）。
- `geometry_bodies.csv`：Gmsh 可读取的逐实体表（共 1,325 行：fengmen 77、keti 14、问题风门 1,227、PRD_BYD 2、fengmen_remesh 2、bufenketi/wentiketi 各 1、Geom.igs 1），包含体积、中心、包围盒、尺寸。
- `catpart_objects.csv`：COMSOL 导入 CATPart 的部件/对象名称清单（fengmen 与 zhixingqi 各 75 个、wentifengmen 6 个）。

---
*说明：本报告只读分析，未修改 本地 CAD 数据目录（路径已脱敏） 下任何原始 CAD 文件。Gmsh 4.15.2 / COMSOL 6.4 的导入数值来自各自内核；失败项已明确标注，未用推测值填充。*
