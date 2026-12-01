#include "composite_body.hpp"

#include <cmath>

Eigen::Matrix3d compute_zyx_angular_velocity_matrix(const Eigen::Vector3d& theta)
{
    const double s2 = std::sin(theta(1));
    const double c2 = std::cos(theta(1));
    const double s3 = std::sin(theta(2));
    const double c3 = std::cos(theta(2));

    Eigen::Matrix3d H;
    H << -s2, 0.0, 1.0,
         c2 * s3, c3, 0.0,
         c2 * c3, -s3, 0.0;
    return H;
}
