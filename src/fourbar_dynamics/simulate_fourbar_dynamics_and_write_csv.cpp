#include "fourbar_dynamics.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

void simulate_fourbar_dynamics_and_write_csv(
    const FourBarParams& params,
    const std::string& output_path)
{
    constexpr double dt = 1e-5;
    constexpr double t_end = 10.0;
    constexpr double record_interval = 0.01;

    const int steps = static_cast<int>(std::llround(t_end / dt));
    const int record_every = static_cast<int>(std::llround(record_interval / dt));

    Eigen::VectorXd state(8);
    state << 1.0, 0.0, 1.28, 0.96,
             0.0, 1.0, 0.96, 0.72;

    const auto derivative = [&params](double, const Eigen::VectorXd& y) {
        const Eigen::Vector4d q = y.head<4>();
        const Eigen::Vector4d qd = y.tail<4>();

        Eigen::Vector4d qdd;
        Eigen::Vector3d lambda;
        solve_fourbar_dae_for_accelerations_and_constraint_forces(
            params, q, qd, qdd, lambda);

        Eigen::VectorXd dydt(8);
        dydt.head<4>() = qd;
        dydt.tail<4>() = qdd;
        return dydt;
    };

    const std::filesystem::path path(output_path);
    if (!path.parent_path().empty())
        std::filesystem::create_directories(path.parent_path());

    std::ofstream file(output_path);
    if (!file)
        throw std::runtime_error("无法打开输出文件: " + output_path);

    file << "t,x1,y1,x2,y2,x1d,y1d,x2d,y2d,kinetic_energy,potential_energy,total_energy,constraint_norm\n";
    file << std::scientific << std::setprecision(16);

    const Eigen::Vector4d q0 = state.head<4>();
    const Eigen::Vector4d qd0 = state.tail<4>();
    const double E0 = compute_fourbar_total_mechanical_energy(params, q0, qd0);

    double max_energy_drift = 0.0;
    double max_constraint_norm = 0.0;
    double final_constraint_norm = 0.0;
    double t = 0.0;

    std::cout << "正在积分四连杆动力学（" << steps << " 步，dt=" << dt << " s）...\n";

    for (int step = 0; step <= steps; ++step) {
        const Eigen::Vector4d q = state.head<4>();
        const Eigen::Vector4d qd = state.tail<4>();
        const double T = compute_fourbar_kinetic_energy(params, qd);
        const double V = compute_fourbar_gravity_potential_energy(params, q);
        const double E = T + V;
        const double cnorm = compute_fourbar_constraint_norm(params, q);

        max_energy_drift = std::max(max_energy_drift, std::abs(E - E0));
        max_constraint_norm = std::max(max_constraint_norm, cnorm);
        final_constraint_norm = cnorm;

        if (step % record_every == 0) {
            file << t << ','
                 << q(0) << ',' << q(1) << ',' << q(2) << ',' << q(3) << ','
                 << qd(0) << ',' << qd(1) << ',' << qd(2) << ',' << qd(3) << ','
                 << T << ',' << V << ',' << E << ',' << cnorm << '\n';
        }

        if (step == steps)
            break;

        state = advance_state_by_one_rk4_step(derivative, t, state, dt);
        t += dt;

        if (steps >= 10 && step % (steps / 10) == 0)
            std::cout << "  " << 100 * step / steps << "%\n";
    }

    std::cout << "四连杆动力学完成。\n";
    std::cout << std::scientific << std::setprecision(6);
    std::cout << "  初始总能量 E0 = " << E0 << " J\n";
    std::cout << "  最大能量漂移 = " << max_energy_drift << " J\n";
    std::cout << "  相对能量漂移 = " << max_energy_drift / std::abs(E0) << "\n";
    std::cout << "  最大约束违约 = " << max_constraint_norm << "\n";
    std::cout << "  末端约束违约 = " << final_constraint_norm << "\n";
    std::cout << std::fixed << std::setprecision(6);
    std::cout << "  结果已写入 " << output_path << "\n";
}
