#include "composite_body.hpp"

#include <cmath>

using Eigen::Matrix3d;
using Eigen::Vector3d;
using std::cos;
using std::sin;

Matrix3d zyx_angular_velocity_matrix(const Vector3d& theta)
{
    const double s2 = sin(theta(1));
    const double c2 = cos(theta(1));
    const double s3 = sin(theta(2));
    const double c3 = cos(theta(2));

    Matrix3d H;
    H << -s2, 0.0, 1.0,
         c2 * s3, c3, 0.0,
         c2 * c3, -s3, 0.0;
    return H;
}
