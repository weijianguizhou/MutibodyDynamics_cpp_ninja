#pragma once

#include <algorithm>
#include <cmath>
#include <functional>
#include <type_traits>
#include <vector>

#include <Eigen/Dense>

// ============================================================
// 基础工具
// ============================================================
Eigen::Matrix3d skew(const Eigen::Vector3d &v);

// 列主元高斯消元。
// 返回 0 成功；1 维度不匹配；3 主元过小（矩阵奇异）。
int gauss_solve(const Eigen::MatrixXd &A,
                const Eigen::VectorXd &b,
                Eigen::VectorXd &x,
                double tol = 1e-12);

// 兼容报告代码中的旧拼写。
inline int GuassSolver(const Eigen::MatrixXd &A,
                       const Eigen::VectorXd &b,
                       Eigen::VectorXd &x,
                       double tol = 1e-12)
{
    return gauss_solve(A, b, x, tol);
}

// 差商求导
template <class F>
auto dt(F X, double t = 1, double h = 1e-7)
{
    using Ret = std::decay_t<decltype(X(t))>;
    Ret out = (X(t + h) - X(t - h)) / (2.0 * h);
    return out;
}

// 雅可比矩阵（数值）
template <class F>
Eigen::MatrixXd jacobian(F f, const Eigen::VectorXd &x, double rel = 1e-6)
{
    const int n = int(x.size());
    const int m = int(f(x).size());
    Eigen::MatrixXd J(m, n);
    for (int j = 0; j < n; ++j) {
        const double h = rel * (std::max)(1.0, std::abs(x(j))); // 逐列自适应步长
        Eigen::VectorXd xp = x, xm = x;
        xp(j) += h;
        xm(j) -= h;
        J.col(j) = (f(xp) - f(xm)) / (2.0 * h);
    }
    return J;
}

// 带时间的版本
template <class F>
Eigen::MatrixXd jacobian(F f, double t, const Eigen::VectorXd &x, double rel = 1e-6)
{
    const int n = int(x.size());
    const int m = int(f(t, x).size());
    Eigen::MatrixXd J(m, n);
    for (int j = 0; j < n; ++j) {
        const double h = rel * (std::max)(1.0, std::abs(x(j)));
        Eigen::VectorXd xp = x, xm = x;
        xp(j) += h;
        xm(j) -= h;
        J.col(j) = (f(t, xp) - f(t, xm)) / (2.0 * h);
    }
    return J;
}

// 已知解析雅可比时
template <class F, class J>
Eigen::MatrixXd jacobian_analytic(F f, J jac, const Eigen::VectorXd &x)
{
    (void)f; // 仅用于保证签名和调用点一致，实际不参与计算
    return jac(x);
}

// 固定步长 RK4
template <class F>
Eigen::MatrixXd rk4_fixed(F f, const Eigen::VectorXd &x0, double t0, double t1, int steps)
{
    using Vec = Eigen::VectorXd;
    const double h = (t1 - t0) / steps;
    Eigen::MatrixXd out(x0.size(), steps + 1);
    Vec x = x0;
    double t = t0;
    out.col(0) = x;
    for (int i = 0; i < steps; ++i) {
        const Vec k1 = f(t, x);
        const Vec k2 = f(t + h / 2.0, x + (h / 2.0) * k1);
        const Vec k3 = f(t + h / 2.0, x + (h / 2.0) * k2);
        const Vec k4 = f(t + h, x + h * k3);
        x += (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        t += h;
        out.col(i + 1) = x;
    }
    return out;
}

// ============================================================
// 非线性方程组
// ============================================================
using VecFn = std::function<Eigen::VectorXd(const Eigen::VectorXd &)>;
using MatFn = std::function<Eigen::MatrixXd(const Eigen::VectorXd &)>;
using TimeVecFn = std::function<Eigen::VectorXd(double, const Eigen::VectorXd &)>;

// 非模板入口（定义在 math.cpp），供跨编译单元调用
Eigen::MatrixXd numeric_jacobian(const VecFn &f, const Eigen::VectorXd &x, double rel = 1e-6);

// 普通 Newton 法：J dx = -F。
// 与报告代码一致：max_iter 次迭代，残差小于 tol 即成功；
// 最后再用 1e-9 的残差阈值兜底。
bool newton_solve(const VecFn &residual,
                  const MatFn &jacobian,
                  Eigen::VectorXd &x,
                  int max_iter = 100,
                  double tol = 1e-10);

// ============================================================
// 二阶判据
// ============================================================
enum class SecondOrderType {
    Minimum,
    Maximum,
    Saddle,
    Inconclusive
};

struct SecondOrderResult {
    SecondOrderType type = SecondOrderType::Inconclusive;
    bool one_dimensional = false; // 是否走了报告代码的一维余子式分支
    double q = 0.0;               // 一维分支的 d^T H d
    Eigen::VectorXd eigenvalues;  // 高维分支的 Z^T H Z 特征值
};

// C: 约束雅可比 (nc x nq)；H: 加权 Hessian L_xx (nq x nq)。
// 当 nq = nc + 1 且余子式零空间向量非零时，沿用 d^T H d；
// 否则用零空间基 Z 的约化 Hessian 特征值判定。
SecondOrderResult second_order_test(const Eigen::MatrixXd &C,
                                    const Eigen::MatrixXd &H,
                                    double tol = 1e-9);

const char *to_string(SecondOrderType type);
