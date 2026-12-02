#include "math.hpp"

using Eigen::MatrixXd;
using Eigen::VectorXd;
using std::function;

bool newton_solve(
    const function<VectorXd(const VectorXd&)>& residual,
    const function<MatrixXd(const VectorXd&)>& jacobian,
    VectorXd& x,
    double residual_tolerance,
    double step_tolerance,
    int max_iterations)
{
    for (int iter = 0; iter < max_iterations; ++iter) {
        const VectorXd F = residual(x);
        if (F.norm() < residual_tolerance)
            return true;

        VectorXd dx;
        if (gauss_solve(jacobian(x), -F, dx) != 0)
            return false;

        x += dx;

        if (dx.norm() < step_tolerance)
            break;
    }

    return residual(x).norm() < 1e-9;
}
