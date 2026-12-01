#include "composite_body.hpp"

#include "math.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

void simulate_composite_body_dynamics_and_write_csv(
    const CompositeBodyParams& params,
    const Eigen::VectorXd& initial_state,
    const std::string& output_path)
{
    constexpr double dt = 1e-5;
    constexpr double t_end = 2.0;
    constexpr double record_interval = 0.01;

    const int steps = static_cast<int>(std::llround(t_end / dt));
    const int record_every = static_cast<int>(std::llround(record_interval / dt));

    const CompositeBodyProperties properties =
        compute_composite_body_mass_properties(params);

    Eigen::VectorXd state = initial_state;

    const auto derivative = [&params, &properties](double, const Eigen::VectorXd& y) {
        const Eigen::Vector3d theta = y.segment<3>(3);
        const Eigen::Vector3d theta_dot = y.segment<3>(9);

        const Eigen::Matrix<double, 6, 6> M =
            compute_composite_body_mass_matrix(properties, theta);
        const Eigen::Matrix<double, 6, 1> h =
            compute_composite_body_rhs_vector(params, properties, theta, theta_dot);

        const Eigen::MatrixXd M_dynamic = M;
        const Eigen::VectorXd h_dynamic = h;

        Eigen::VectorXd qdd;
        if (solve_linear_system_with_gauss_elimination(M_dynamic, h_dynamic, qdd) != 0)
            throw std::runtime_error("组合体质量矩阵求解失败");

        Eigen::VectorXd dydt(12);
        dydt.segment<3>(0) = y.segment<3>(6);
        dydt.segment<3>(3) = theta_dot;
        dydt.segment<3>(6) = qdd.head<3>();
        dydt.segment<3>(9) = qdd.tail<3>();
        return dydt;
    };

    const std::filesystem::path path(output_path);
    if (!path.parent_path().empty())
        std::filesystem::create_directories(path.parent_path());

    std::ofstream file(output_path);
    if (!file)
        throw std::runtime_error("无法打开输出文件: " + output_path);

    file << "t,x,y,z,theta1,theta2,theta3,xd,yd,zd,theta1d,theta2d,theta3d,"
            "kinetic_energy,potential_energy,total_energy\n";
    file << std::scientific << std::setprecision(16);

    const double E0 =
        compute_composite_body_total_mechanical_energy(params, properties, state);

    double max_energy_drift = 0.0;
    double t = 0.0;

    std::cout << std::fixed << std::setprecision(6);
    std::cout << "组合体质量特性：\n";
    std::cout << "  m1 = " << properties.m1 << " kg\n";
    std::cout << "  m2 = " << properties.m2 << " kg\n";
    std::cout << "  m  = " << properties.m << " kg\n";
    std::cout << "  zC = " << properties.zC << " m\n";
    std::cout << "  Jt = " << properties.Jt << " kg·m^2\n";
    std::cout << "  Jz = " << properties.Jz << " kg·m^2\n";
    std::cout << "正在积分组合体动力学（" << steps << " 步，dt=" << dt << " s）...\n";

    for (int step = 0; step <= steps; ++step) {
        const double T =
            compute_composite_body_kinetic_energy(properties, state);
        const double V =
            compute_composite_body_gravity_potential_energy(params, properties, state);
        const double E = T + V;
        max_energy_drift = std::max(max_energy_drift, std::abs(E - E0));

        if (step % record_every == 0) {
            file << t << ','
                 << state(0) << ',' << state(1) << ',' << state(2) << ','
                 << state(3) << ',' << state(4) << ',' << state(5) << ','
                 << state(6) << ',' << state(7) << ',' << state(8) << ','
                 << state(9) << ',' << state(10) << ',' << state(11) << ','
                 << T << ',' << V << ',' << E << '\n';
        }

        if (step == steps)
            break;

        state = advance_state_by_one_rk4_step(derivative, t, state, dt);
        t += dt;

        if (steps >= 10 && step % (steps / 10) == 0)
            std::cout << "  " << 100 * step / steps << "%\n";
    }

    std::cout << "组合体动力学完成。\n";
    std::cout << std::scientific << std::setprecision(6);
    std::cout << "  初始总能量 E0 = " << E0 << " J\n";
    std::cout << "  最大能量漂移 = " << max_energy_drift << " J\n";
    std::cout << "  相对能量漂移 = " << max_energy_drift / std::abs(E0) << "\n";
    std::cout << std::fixed << std::setprecision(6);
    std::cout << "  结果已写入 " << output_path << "\n";
}
