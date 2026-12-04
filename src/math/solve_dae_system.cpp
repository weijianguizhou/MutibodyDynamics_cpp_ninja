#include "math.hpp"

using Eigen::MatrixXd;
using Eigen::VectorXd;

int solve_dae_system(
    const MatrixXd& mass_matrix,
    const MatrixXd& constraint_jacobian,
    const VectorXd& generalized_force,
    const VectorXd& constraint_acceleration,
    VectorXd& qdd,
    VectorXd& lambda,
    double tolerance)
{
    const int n = static_cast<int>(mass_matrix.rows());
    const int m = static_cast<int>(constraint_jacobian.rows());

    if (mass_matrix.cols() != n ||
        constraint_jacobian.cols() != n ||
        generalized_force.size() != n ||
        constraint_acceleration.size() != m)
        return 1;

    MatrixXd A = MatrixXd::Zero(n + m, n + m);
    A.topLeftCorner(n, n) = mass_matrix;
    A.topRightCorner(n, m) = constraint_jacobian.transpose();
    A.bottomLeftCorner(m, n) = constraint_jacobian;

    VectorXd rhs(n + m);
    rhs.head(n) = generalized_force;
    rhs.tail(m) = constraint_acceleration;

    VectorXd solution;
    const int status = gauss_solve(A, rhs, solution, tolerance);
    if (status != 0)
        return status;

    qdd = solution.head(n);
    lambda = solution.tail(m);
    return 0;
}
