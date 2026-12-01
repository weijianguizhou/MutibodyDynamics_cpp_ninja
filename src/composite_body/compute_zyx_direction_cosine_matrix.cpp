#include "composite_body.hpp"

#include <cmath>

Eigen::Matrix3d compute_zyx_direction_cosine_matrix(const Eigen::Vector3d& theta)
{
    const double c1 = std::cos(theta(0));
    const double s1 = std::sin(theta(0));
    const double c2 = std::cos(theta(1));
    const double s2 = std::sin(theta(1));
    const double c3 = std::cos(theta(2));
    const double s3 = std::sin(theta(2));

    Eigen::Matrix3d A;
    A << c1 * c2, c1 * s2 * s3 - s1 * c3, s1 * s3 + c1 * s2 * c3,
         s1 * c2, s1 * s2 * s3 + c1 * c3, s1 * s2 * c3 - c1 * s3,
         -s2, c2 * s3, c2 * c3;
    return A;
}
