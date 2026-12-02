#include "rotation_matrix.hpp"

#include <Eigen/Eigenvalues>

using Eigen::EigenSolver;
using Eigen::Matrix3d;
using Eigen::Vector3cd;

Vector3cd dcm_eigenvalues(const Matrix3d& A)
{
    EigenSolver<Matrix3d> solver(A);
    return solver.eigenvalues();
}
