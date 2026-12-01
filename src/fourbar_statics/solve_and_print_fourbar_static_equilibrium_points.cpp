#include "fourbar.hpp"

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <vector>

void solve_and_print_fourbar_static_equilibrium_points(const FourBarParams& params)
{
    std::vector<Eigen::VectorXd> solutions;
    constexpr double dedup_tolerance = 1e-6;

    for (const Eigen::Vector4d& q0 : get_fourbar_initial_guess_positions()) {
        Eigen::VectorXd z(7);
        z.head<4>() = q0;
        z.tail<3>().setOnes();

        const auto residual = [&params](const Eigen::VectorXd& x) {
            return build_fourbar_kkt_residual_vector(params, x);
        };
        const auto jacobian = [&params](const Eigen::VectorXd& x) {
            return build_fourbar_kkt_jacobian_matrix(params, x);
        };

        if (!solve_nonlinear_system_with_newton_raphson(residual, jacobian, z))
            continue;

        bool is_new = true;
        for (const Eigen::VectorXd& solution : solutions) {
            if ((z - solution).norm() < dedup_tolerance) {
                is_new = false;
                break;
            }
        }

        if (is_new)
            solutions.push_back(z);
    }

    std::sort(solutions.begin(), solutions.end(),
              [&params](const Eigen::VectorXd& a, const Eigen::VectorXd& b) {
                  const Eigen::Vector4d qa = a.head<4>();
                  const Eigen::Vector4d qb = b.head<4>();
                  return compute_fourbar_gravity_potential_energy(params, qa) <
                         compute_fourbar_gravity_potential_energy(params, qb);
              });

    std::cout << "共找到 " << solutions.size() << " 个驻点解：\n";
    std::cout << std::fixed << std::setprecision(6);

    for (std::size_t k = 0; k < solutions.size(); ++k) {
        const Eigen::Vector4d q = solutions[k].head<4>();
        const Eigen::Vector3d lambda = solutions[k].tail<3>();
        const Eigen::Matrix<double, 3, 4> C =
            compute_fourbar_constraint_jacobian_matrix(params, q);
        const Eigen::Matrix4d H =
            compute_fourbar_weighted_constraint_hessian(params, q, lambda);
        const SecondOrderResult second =
            classify_stationary_point_by_second_order_criterion(C, H);
        const double V = compute_fourbar_gravity_potential_energy(params, q);

        std::cout << "\n解 " << k + 1 << "：\n";
        std::cout << "  (x1, y1) = (" << q(0) << ", " << q(1) << ")\n";
        std::cout << "  (x2, y2) = (" << q(2) << ", " << q(3) << ")\n";
        std::cout << "  (lambda1, lambda2, lambda3) = ("
                  << lambda(0) << ", " << lambda(1) << ", " << lambda(2) << ")\n";
        std::cout << "  势能 V = " << V << "\n";
        std::cout << "  二阶判据 Q = " << second.q
                  << "  ->  " << convert_second_order_type_to_string(second.type) << "\n";
    }
}
