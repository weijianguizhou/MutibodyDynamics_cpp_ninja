#pragma once

#include <Eigen/Dense>

Eigen::Matrix3d skew(const Eigen::Vector3d &v);

template <class F>
Eigen::MatrixXd dt(F X, double t, double h = 1e-7)
{
    return (X(t + h) - X(t - h)) / (2.0 * h);
}
