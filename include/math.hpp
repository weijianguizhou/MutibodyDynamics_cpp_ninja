#pragma once

#include <type_traits>

#include <Eigen/Dense>

Eigen::Matrix3d skew(const Eigen::Vector3d &v);

// X 必须是「关于 t 的函数」而不是数值；返回同尺寸的普通矩阵对象
template <class F>
auto dt(F X, double t = 1, double h = 1e-7)
{
    using Ret = std::decay_t<decltype(X(t))>;
    Ret out = (X(t + h) - X(t - h)) / (2.0 * h);
    return out;
}
