#include "composite_body.hpp"

#include <cmath>

Eigen::Matrix3d compute_composite_body_coupling_matrix(
    const CompositeBodyProperties& properties,
    const Eigen::Vector3d& theta)
{
    const double c2 = std::cos(theta(1));
    const double s2 = std::sin(theta(1));
    const double s3 = std::sin(theta(2));
    const double c3 = std::cos(theta(2));
    const double zC = properties.zC;

    Eigen::Matrix3d B;
    B << zC * c2 * s3, zC * c3, 0.0,
         zC * s2, 0.0, -zC,
         0.0, 0.0, 0.0;
    return B;
}
