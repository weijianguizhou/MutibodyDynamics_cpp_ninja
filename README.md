# 南京理工大学武器系统动力学建模与仿真课程报告配套代码

多体系统动力学课程报告配套 C++ 程序，包含反对称矩阵、四连杆静力学与动力学、方向余弦矩阵、圆锥+圆柱组合体动力学五个部分。

## 程序内容

1. 反对称矩阵：输入三个数，输出对应的反对称矩阵。
2. 四连杆静力学：Newton 法求全部驻点，用二阶判据判断极小/极大。
3. 四连杆动力学：指标-1 DAE，固定步长 RK4 积分 10 s。
4. 方向余弦矩阵：正交性、行列式、特征值、转轴转角和 Rodrigues 公式验证。
5. 组合体动力学：采用报告附录给定的参数和初始状态，固定步长 RK4 积分 2 s。

## 仓库结构

```text
include/
  math.hpp                 通用数值函数声明
  fourbar.hpp              四连杆参数、约束、势能与静力学
  fourbar_dynamics.hpp     四连杆动力学
  dcm.hpp                  方向余弦矩阵与 Rodrigues 公式
  composite_body.hpp       圆锥+圆柱组合体动力学
src/
  main.cpp                 程序入口：按顺序运行五道题
  math/                    gauss_solve、solve_dae_system、newton_solve、rk4_step、skew_matrix、classify_stationary_point
  fourbar_statics/         constraint_*、kkt_*、gravity_potential_*、solve_equilibrium_points、print_equilibrium_points
  fourbar_dynamics/        mass_matrix、generalized_force、simulate_and_write_csv
  dcm/                     dcm_*、is_orthogonal、rotation_axis/angle、rodrigues_matrix
  composite_body/          mass_properties、zyx_*、coupling_matrix、rhs、simulate_and_write_csv
scripts/
  plot_fourbar_dynamics.py     四连杆结果绘图
  plot_composite_dynamics.py   组合体结果绘图
CMakeLists.txt
```

每个有算法的函数单独放在一个 `.cpp` 文件中，文件名与函数同名；`main.cpp` 只负责按顺序调用和读取输入。

## 代码命名与风格

- 函数名不重复模块前缀，模块由目录和头文件区分。
- 纯计算用名词：`constraint_jacobian`、`mass_matrix`、`kinetic_energy`。
- 有动作或副作用的保留动词：`solve_dae`、`simulate_and_write_csv`、`print_dcm_checks`。
- 两个模型共用的同名函数用重载区分：`mass_matrix`、`kinetic_energy`、`gravity_potential_energy`、`total_energy`、`simulate_and_write_csv`。
- 头文件使用 `Eigen::`/`std::` 全限定；`.cpp` 顶部按实际使用添加定向 `using` 声明，不使用 `using namespace`。

## 使用工具

`CMake 4.3.2 + Ninja 1.13.2 + clang++ 23.1.6`

依赖库：`Eigen 5.0.0`，默认路径 `D:/libs/eigen-5.0.0`，可通过 `-DEIGEN_DIR=...` 修改。

使用编辑器 `Zed`，配置见 `.zed`。

![Zed图标](figure/Zed图标.jpg)

## 构建与运行

```powershell
cmake -S . -B build -G Ninja
cmake --build build
.\build\main.exe
```

`CMakeLists.txt` 默认查找 `clang++`，并默认使用 Release 构建。如果需要换编译器，第一次配置时传入 `-DCMAKE_CXX_COMPILER=...`，并先清空 `build/`。

运行流程：

1. 输入三个数，验证反对称矩阵。
2. 程序依次完成四连杆静力学、四连杆动力学和方向余弦矩阵验证。
3. 程序直接采用报告附录的组合体算例参数和初值，不再从键盘读取这 12 个数。

组合体几何与密度固定为 `H1=4`、`H2=3`、`R=1.2`、`rho=1000`、`g=9.8`，
初始状态固定为

```text
q0  = [0, 0, 0, 0.3, 0.4, 0.5]                 （m, rad）
qd0 = [0.2, -0.1, 0.3, 0.4, -0.2, 0.7]         （m/s, rad/s）
```

积分时长 2 s。

除第 1 项反对称矩阵测试外，程序不再从键盘读取参数。四连杆参数和初值分别定义在
`include/fourbar.hpp`、`include/fourbar_dynamics.hpp`，组合体参数和初值定义在
`include/composite_body.hpp`，数值与报告一致。

ZYX 欧拉角在 `theta2 = ±90°` 附近会奇异，输入初值时请避开。

## 输出与绘图

程序会生成：

```text
results/fourbar_dynamics.csv
results/composite_dynamics.csv
```

使用 uv 环境画图：

```powershell
uv run python scripts/plot_fourbar_dynamics.py
uv run python scripts/plot_composite_dynamics.py
```

对应图片保存在 `results/fourbar_dynamics.png` 和 `results/composite_dynamics.png`。

## 数值方法

- 静力学：Newton--Raphson 迭代，线性方程组用列主元高斯消元；二阶判据用约束雅可比的余子式构造零空间向量 `d`，计算 `Q = dᵀ H d`。
- 动力学：固定步长四阶 Runge--Kutta，`dt = 1e-5 s`；四连杆每步求解指标-1 DAE，组合体每步求解 `M(q) qdd = h(q, qd)`。
- 能量和约束违约在积分过程中逐步统计，CSV 每 0.01 s 记录一次。

## 后期工作

目标是把当前课程程序逐步扩展为面向机器人系统的通用多体动力学仿真软件。核心沿用“广义坐标 + 约束方程 + KKT/DAE”的路线，代码组织采用 `Model`、`State`、`Constraint` 等结构体加自由函数，保持现有风格。

### 近期

- 抽象通用模型层：刚体、关节、约束和驱动用 `Model`/`State` 结构体描述，把四连杆和组合体迁移为通用模型的实例。
- 支持 URDF 导入：解析刚体、关节树和惯性参数；关节先覆盖 `fixed`、`revolute`、`prismatic`，并支持关节力矩输入。XML 解析可选 `pugixml` 或 `tinyxml2`。
- 保持现有数值方案：固定步长 RK4 + 稠密高斯消元，先验证通用模型的正确性；输出仍为 CSV，配合 Python 绘图检查能量漂移和约束违约。

### 中期

- 数值稳健性：加入 Baumgarte 稳定化或约束投影，评估变步长/隐式积分和稀疏求解的收益。
- 验证与测试：为典型机构建立回归算例，自动检查能量守恒、约束违约以及与解析解的对比。
- 可视化过渡：用 `rerun`、`meshcat` 等工具做 Python 3D 动画和轨迹回放。

### 长期

- 浮动基座与闭链：支持 `floating` 关节和一般闭环约束，覆盖四足、人形和并联机构。
- 接触与摩擦：加入碰撞检测、接触约束和摩擦模型，向完整机器人仿真扩展。
- Python 接口：用 `pybind11` 等方案提供脚本化建模、仿真和结果分析接口。
- 性能与并行：引入稀疏/分块线性求解和并行计算，支撑更大模型和更长仿真。

上述工具均为候选方案，具体选型在对应阶段开始前再确定。

## AI 工具

本项目在代码编写、重构和文档整理过程中使用了以下 AI 工具：

- **OpenCode**：AI 编程助手运行环境。
- **DeepSeek V4.1 Flash**：辅助代码编写、重构与 README 整理。

AI 工具仅作为辅助，最终代码和结论由作者确认。
