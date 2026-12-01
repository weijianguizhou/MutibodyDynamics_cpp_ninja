#include "rotation_matrix.hpp"

bool check_direction_cosine_matrix_is_orthogonal(
    const Eigen::Matrix3d& A,
    double tolerance)
{
    const Eigen::Matrix3d error =
        A.transpose() * A - Eigen::Matrix3d::Identity();
    return error.norm() < tolerance;
}
