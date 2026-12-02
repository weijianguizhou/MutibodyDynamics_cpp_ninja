#include "composite_body.hpp"

#include <cmath>

using Eigen::Matrix3d;
using Eigen::Vector3d;
using std::cos;
using std::sin;

Matrix3d coupling_matrix(
    const CompositeBodyProperties& properties,
    const Vector3d& theta)
{
    const double c2 = cos(theta(1));
    const double s2 = sin(theta(1));
    const double s3 = sin(theta(2));
    const double c3 = cos(theta(2));
    const double zC = properties.zC;

    Matrix3d B;
    B << zC * c2 * s3, zC * c3, 0.0,
         zC * s2, 0.0, -zC,
         0.0, 0.0, 0.0;
    return B;
}
