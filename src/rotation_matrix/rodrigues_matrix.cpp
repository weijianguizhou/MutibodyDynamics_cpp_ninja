#include "rotation_matrix.hpp"

#include <cmath>

#include "math.hpp"

using Eigen::Matrix3d;
using Eigen::Vector3d;
using std::cos;
using std::sin;

Matrix3d rodrigues_matrix(
    const Vector3d& axis,
    double angle)
{
    const Vector3d n = axis.normalized();
    const Matrix3d I = Matrix3d::Identity();

    return I * cos(angle) +
           (1.0 - cos(angle)) * n * n.transpose() +
           sin(angle) * skew_matrix(n);
}
