#include "math.hpp"

bool solve_nonlinear_system_with_newton_raphson(
    const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& residual,
    const std::function<Eigen::MatrixXd(const Eigen::VectorXd&)>& jacobian,
    Eigen::VectorXd& x,
    double residual_tolerance,
    double step_tolerance,
    int max_iterations)
{
    for (int iter = 0; iter < max_iterations; ++iter) {
        const Eigen::VectorXd F = residual(x);
        if (F.norm() < residual_tolerance)
            return true;

        Eigen::VectorXd dx;
        if (solve_linear_system_with_gauss_elimination(jacobian(x), -F, dx) != 0)
            return false;

        x += dx;

        if (dx.norm() < step_tolerance)
            break;
    }

    return residual(x).norm() < 1e-9;
}
