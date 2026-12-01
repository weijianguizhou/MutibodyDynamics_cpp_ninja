#include "composite_body.hpp"

Eigen::Matrix<double, 6, 6> compute_composite_body_mass_matrix(
    const CompositeBodyProperties& properties,
    const Eigen::Vector3d& theta)
{
    const Eigen::Matrix3d A = compute_zyx_direction_cosine_matrix(theta);
    const Eigen::Matrix3d H = compute_zyx_angular_velocity_matrix(theta);
    const Eigen::Matrix3d B = compute_composite_body_coupling_matrix(properties, theta);
    const Eigen::Matrix3d J =
        Eigen::Vector3d(properties.Jt, properties.Jt, properties.Jz).asDiagonal();

    Eigen::Matrix<double, 6, 6> M;
    M.topLeftCorner<3, 3>() = properties.m * Eigen::Matrix3d::Identity();
    M.topRightCorner<3, 3>() = properties.m * A * B;
    M.bottomLeftCorner<3, 3>() = properties.m * B.transpose() * A.transpose();
    M.bottomRightCorner<3, 3>() = H.transpose() * J * H;
    return M;
}
