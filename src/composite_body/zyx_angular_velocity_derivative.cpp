#include "composite_body.hpp"

#include <cmath>

using Eigen::Matrix3d;
using Eigen::Vector3d;
using std::cos;
using std::sin;

Matrix3d zyx_angular_velocity_derivative(
    const Vector3d& theta,
    const Vector3d& theta_dot)
{
    const double c2 = cos(theta(1));
    const double s2 = sin(theta(1));
    const double s3 = sin(theta(2));
    const double c3 = cos(theta(2));

    Matrix3d Hdot;
    Hdot << -c2 * theta_dot(1), 0.0, 0.0,
        -s2 * s3 * theta_dot(1) + c2 * c3 * theta_dot(2),
        -s3 * theta_dot(2), 0.0,
        -s2 * c3 * theta_dot(1) - c2 * s3 * theta_dot(2),
        -c3 * theta_dot(2), 0.0;
    return Hdot;
}
