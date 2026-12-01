#include "rotation_matrix.hpp"

#include <algorithm>
#include <cmath>

double compute_rotation_angle_from_direction_cosine_matrix(const Eigen::Matrix3d& A)
{
    const double cos_angle = 0.5 * (A.trace() - 1.0);
    return std::acos(std::clamp(cos_angle, -1.0, 1.0));
}
