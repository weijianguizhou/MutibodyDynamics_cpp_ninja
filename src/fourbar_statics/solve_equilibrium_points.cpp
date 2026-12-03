#include "fourbar.hpp"

#include <algorithm>
#include <vector>

//避免命名污染
using Eigen::Vector4d;
using Eigen::VectorXd;
using std::sort;
using std::vector;

vector<VectorXd> solve_equilibrium_points(const FourBarParams& params)
{
    vector<VectorXd> solutions;
    constexpr double dedup_tolerance = 1e-6;

    for (const Vector4d& q0 : initial_guess_positions()) {
        VectorXd z(7);
        z.head<4>() = q0;
        z.tail<3>().setOnes();

        const auto residual = [&params](const VectorXd& x) {
            return kkt_residual(params, x);
        };
        const auto jacobian = [&params](const VectorXd& x) {
            return kkt_jacobian(params, x);
        };

        if (!newton_solve(residual, jacobian, z))
            continue;

        bool is_new = true;
        for (const VectorXd& solution : solutions) {
            if ((z - solution).norm() < dedup_tolerance) {
                is_new = false;
                break;
            }
        }

        if (is_new)
            solutions.push_back(z);
    }

    sort(solutions.begin(), solutions.end(),
              [&params](const VectorXd& a, const VectorXd& b) {
                  const Vector4d qa = a.head<4>();
                  const Vector4d qb = b.head<4>();
                  return gravity_potential_energy(params, qa) <
                         gravity_potential_energy(params, qb);
              });

    return solutions;
}
