#include "rotation_matrix.hpp"

#include <cmath>

#include "math.hpp"

Eigen::Matrix3d build_rodrigues_rotation_matrix(
    const Eigen::Vector3d& axis,
    double angle)
{
    const Eigen::Vector3d n = axis.normalized();
    const Eigen::Matrix3d I = Eigen::Matrix3d::Identity();

    return I * std::cos(angle) +
           (1.0 - std::cos(angle)) * n * n.transpose() +
           std::sin(angle) * compute_skew_symmetric_matrix(n);
}
