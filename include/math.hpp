#pragma once

#include <cmath>
#include <functional>
#include <type_traits>

#include <Eigen/Dense>

// 基础工具
Eigen::Matrix3d skew(const Eigen::Vector3d &v);

// 差商求导
template <class F>
auto dt(F X, double t = 1, double h = 1e-7)
{
    using Ret = std::decay_t<decltype(X(t))>;
    Ret out = (X(t + h) - X(t - h)) / (2.0 * h);
    return out;
}

// 雅可比矩阵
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
    (void)f;            // 仅用于保证签名和调用点一致，实际不参与计算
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

// 非模板入口（定义在 math.cpp），供跨编译单元调用
// ------------------------------------------------------------------
using VecFn = std::function<Eigen::VectorXd(const Eigen::VectorXd &)>;
using TimeVecFn = std::function<Eigen::VectorXd(double, const Eigen::VectorXd &)>;

Eigen::MatrixXd numeric_jacobian(const VecFn &f, const Eigen::VectorXd &x, double rel = 1e-6);
