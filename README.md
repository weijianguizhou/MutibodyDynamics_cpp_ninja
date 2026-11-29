# 南京理工大学武器系统动力学建模与仿真课程报告配套代码

## 仓库结构

```text
include/
  math.hpp             通用数值函数声明
  Model/
    model.hpp          多体模型抽象基类 IModel
    fourbar.hpp        四连杆模型
src/
  main.cpp             程序入口：斜对称矩阵演示 + 四连杆求解
  math.cpp             高斯消元、Newton 迭代、二阶判据
  Model/
    model.cpp          IModel 的 KKT 残差/雅可比组装
    fourbar.cpp        四连杆的约束、势能与 Hessian
CMakeLists.txt
```

`math` 只放与具体模型无关的数值工具。新增模型时继承 `IModel`，实现
`nq()`、`nc()`、`constraint()`、`constraint_jacobian()`、`potential()`、
`potential_gradient()`、`weighted_hessian()` 和 `initial_guesses()`，再在
`main.cpp` 中替换模型即可；KKT 残差与雅可比由基类统一组装。

## 使用工具：

`CMake4.3.2+ninja1.13.2+clang++23.1.6`

使用编辑器 `Zed`，配置见`.zed`

![Zed图标](figure/Zed图标.jpg)

依赖库：`Eigen5.0.0`

## 使用说明

```powershell
cmake -S . -B build -G Ninja
cmake --build build
.\build\main.exe
```

程序启动后会先要求输入三个数，用于验证 `skew()` 生成的反对称矩阵；输入后
自动求解四连杆机构的全部驻点，并输出坐标、拉格朗日乘子、势能与二阶判据结果。

## 数值方法

- `gauss_solve`：列主元高斯消元，供 Newton 迭代求解 `J Δx = -F`。
- `newton_solve`：普通 Newton 迭代，收敛后检查残差。
- `second_order_test`：约束零空间为 1 维时用余子式向量 `d`，计算
  `Q = dᵀ H d`；零空间维数更高时对 `Zᵀ H Z` 做特征值判定。
