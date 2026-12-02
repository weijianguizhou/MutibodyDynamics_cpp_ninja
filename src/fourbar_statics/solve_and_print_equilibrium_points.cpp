#include "fourbar.hpp"

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <vector>

using Eigen::Matrix;
using Eigen::Matrix4d;
using Eigen::Vector3d;
using Eigen::Vector4d;
using Eigen::VectorXd;
using std::cout;
using std::fixed;
using std::setprecision;
using std::size_t;
using std::sort;
using std::vector;

void solve_and_print_equilibrium_points(const FourBarParams& params)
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

    cout << "共找到 " << solutions.size() << " 个驻点解：\n";
    cout << fixed << setprecision(6);

    for (size_t k = 0; k < solutions.size(); ++k) {
        const Vector4d q = solutions[k].head<4>();
        const Vector3d lambda = solutions[k].tail<3>();
        const Matrix<double, 3, 4> C =
            constraint_jacobian(params, q);
        const Matrix4d H =
            weighted_constraint_hessian(params, q, lambda);
        const SecondOrderResult second =
            classify_stationary_point(C, H);
        const double V = gravity_potential_energy(params, q);

        cout << "\n解 " << k + 1 << "：\n";
        cout << "  (x1, y1) = (" << q(0) << ", " << q(1) << ")\n";
        cout << "  (x2, y2) = (" << q(2) << ", " << q(3) << ")\n";
        cout << "  (lambda1, lambda2, lambda3) = ("
                  << lambda(0) << ", " << lambda(1) << ", " << lambda(2) << ")\n";
        cout << "  势能 V = " << V << "\n";
        cout << "  二阶判据 Q = " << second.q
                  << "  ->  " << to_string(second.type) << "\n";
    }
}
