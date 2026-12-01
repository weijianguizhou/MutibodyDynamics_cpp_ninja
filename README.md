# 南京理工大学武器系统动力学建模与仿真课程报告配套代码

## 仓库结构

```text
include/
  math.hpp                 通用数值函数声明
  fourbar.hpp              四连杆参数、约束、势能与静力学
  fourbar_dynamics.hpp     四连杆动力学
  rotation_matrix.hpp      方向余弦矩阵与 Rodrigues 公式
  composite_body.hpp       圆锥+圆柱组合体动力学
src/
  main.cpp                 程序入口：按顺序运行五道题
  math/                    高斯消元、Newton、RK4、二阶判据
  fourbar_statics/         四连杆约束、KKT 残差与雅可比
  fourbar_dynamics/        四连杆 DAE 与 RK4 积分
  rotation_matrix/         方向余弦矩阵验证
  composite_body/          组合体质量特性、质量矩阵与 RK4 积分
scripts/
  plot_fourbar_dynamics.py 四连杆结果绘图
  plot_composite_dynamics.py 组合体结果绘图
CMakeLists.txt
```

每个有算法的函数单独放在一个 `.cpp` 文件中，文件名直接说明函数作用；`main.cpp` 只负责按顺序调用和读取输入。

## 程序内容

1. 输入三个数，验证反对称矩阵。
2. 四连杆静力学：Newton 法求全部驻点，用二阶判据判断极小/极大。
3. 四连杆动力学：指标-1 DAE，固定步长 RK4 积分 10 s。
4. 方向余弦矩阵：正交性、行列式、特征值、转轴转角和 Rodrigues 公式验证。
5. 组合体动力学：输入初始位姿和初始速度，固定步长 RK4 积分 2 s。

## 使用工具

`CMake 4.3.2 + Ninja 1.13.2 + clang++ 23.1.6`

使用编辑器 `Zed`，配置见 `.zed`。

![Zed图标](figure/Zed图标.jpg)

依赖库：`Eigen 5.0.0`

## 构建与运行

```powershell
cmake -S . -B build -G Ninja
cmake --build build
.\build\main.exe
```

`CMakeLists.txt` 默认查找 `clang++`，并默认使用 Release 构建。如果需要换编译器，第一次配置时传入
`-DCMAKE_CXX_COMPILER=...`，并先清空 `build/`。

运行时会先输入三个数，然后等待四连杆静力学和动力学计算完成；最后输入组合体的 12 个初值：

```text
q0  = [x, y, z, theta1, theta2, theta3]        （弧度）
qd0 = [xd, yd, zd, theta1d, theta2d, theta3d]
```

组合体几何与密度固定为 `H1=4`、`H2=3`、`R=1.2`、`rho=1000`、`g=9.8`，积分时长 2 s。
当前 `results/composite_dynamics.png` 使用的示例输入是：

```text
q0  = [0, 0, 0, 0.3, 0.4, 0.5]
qd0 = [0.2, -0.1, 0.3, 0.4, -0.2, 0.7]
```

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

## AI 工具

本项目在代码编写、重构和文档整理过程中使用了以下 AI 工具：

- **OpenCode**：AI 编程助手运行环境。
- **DeepSeek V4.1 Flash**：辅助代码编写、重构与 README 整理。

AI 工具仅作为辅助，最终代码和结论由作者确认。
