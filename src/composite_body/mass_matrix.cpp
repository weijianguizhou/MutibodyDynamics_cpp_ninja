#include "composite_body.hpp"

using Eigen::Matrix;
using Eigen::Matrix3d;
using Eigen::Vector3d;

Matrix<double, 6, 6> mass_matrix(
    const CompositeBodyProperties& properties,
    const Vector3d& theta)
{
    const Matrix3d A = zyx_dcm(theta);
    const Matrix3d H = zyx_angular_velocity_matrix(theta);
    const Matrix3d B = coupling_matrix(properties, theta);
    const Matrix3d J =
        Vector3d(properties.Jt, properties.Jt, properties.Jz).asDiagonal();

    Matrix<double, 6, 6> M;
    M.topLeftCorner<3, 3>() = properties.m * Matrix3d::Identity();
    M.topRightCorner<3, 3>() = properties.m * A * B;
    M.bottomLeftCorner<3, 3>() = properties.m * B.transpose() * A.transpose();
    M.bottomRightCorner<3, 3>() = H.transpose() * J * H;
    return M;
}
