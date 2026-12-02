#include "rotation_matrix.hpp"

using Eigen::Matrix3d;

bool is_orthogonal(
    const Matrix3d& A,
    double tolerance)
{
    const Matrix3d error =
        A.transpose() * A - Matrix3d::Identity();
    return error.norm() < tolerance;
}
