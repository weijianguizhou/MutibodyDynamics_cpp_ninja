#include "composite_body.hpp"

#include <cmath>

using Eigen::Matrix3d;
using Eigen::Vector3d;
using std::cos;
using std::sin;

Matrix3d zyx_dcm(const Vector3d& theta)
{
    const double c1 = cos(theta(0));
    const double s1 = sin(theta(0));
    const double c2 = cos(theta(1));
    const double s2 = sin(theta(1));
    const double c3 = cos(theta(2));
    const double s3 = sin(theta(2));

    Matrix3d A;
    A << c1 * c2, c1 * s2 * s3 - s1 * c3, s1 * s3 + c1 * s2 * c3,
         s1 * c2, s1 * s2 * s3 + c1 * c3, s1 * s2 * c3 - c1 * s3,
         -s2, c2 * s3, c2 * c3;
    return A;
}
