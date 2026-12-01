#include "composite_body.hpp"

#include <cmath>

Eigen::Matrix3d compute_zyx_angular_velocity_matrix_derivative(
    const Eigen::Vector3d& theta,
    const Eigen::Vector3d& theta_dot)
{
    const double c2 = std::cos(theta(1));
    const double s2 = std::sin(theta(1));
    const double s3 = std::sin(theta(2));
    const double c3 = std::cos(theta(2));

    Eigen::Matrix3d Hdot;
    Hdot << -c2 * theta_dot(1), 0.0, 0.0,
        -s2 * s3 * theta_dot(1) + c2 * c3 * theta_dot(2),
        -s3 * theta_dot(2), 0.0,
        -s2 * c3 * theta_dot(1) - c2 * s3 * theta_dot(2),
        -c3 * theta_dot(2), 0.0;
    return Hdot;
}
