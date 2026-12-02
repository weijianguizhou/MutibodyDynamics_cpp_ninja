#include "rotation_matrix.hpp"

#include <algorithm>
#include <cmath>

using Eigen::Matrix3d;
using std::acos;
using std::clamp;

double rotation_angle(const Matrix3d& A)
{
    const double cos_angle = 0.5 * (A.trace() - 1.0);
    return acos(clamp(cos_angle, -1.0, 1.0));
}
