#include "rotation_matrix.hpp"

#include <Eigen/Eigenvalues>

Eigen::Vector3cd compute_direction_cosine_matrix_eigenvalues(const Eigen::Matrix3d& A)
{
    Eigen::EigenSolver<Eigen::Matrix3d> solver(A);
    return solver.eigenvalues();
}
