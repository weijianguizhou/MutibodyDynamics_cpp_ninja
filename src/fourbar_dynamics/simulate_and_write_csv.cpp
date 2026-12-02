#include "fourbar_dynamics.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

using Eigen::Vector3d;
using Eigen::Vector4d;
using Eigen::VectorXd;
using std::abs;
using std::cout;
using std::fixed;
using std::llround;
using std::max;
using std::ofstream;
using std::runtime_error;
using std::scientific;
using std::setprecision;
using std::string;
namespace fs = std::filesystem;

void simulate_and_write_csv(
    const FourBarParams& params,
    const string& output_path)
{
    constexpr double dt = 1e-5;
    constexpr double t_end = 10.0;
    constexpr double record_interval = 0.01;

    const int steps = static_cast<int>(llround(t_end / dt));
    const int record_every = static_cast<int>(llround(record_interval / dt));

    VectorXd state(8);
    state << 1.0, 0.0, 1.28, 0.96,
             0.0, 1.0, 0.96, 0.72;

    const auto derivative = [&params](double, const VectorXd& y) {
        const Vector4d q = y.head<4>();
        const Vector4d qd = y.tail<4>();

        Vector4d qdd;
        Vector3d lambda;
        solve_dae(
            params, q, qd, qdd, lambda);

        VectorXd dydt(8);
        dydt.head<4>() = qd;
        dydt.tail<4>() = qdd;
        return dydt;
    };

    const fs::path path(output_path);
    if (!path.parent_path().empty())
        fs::create_directories(path.parent_path());

    ofstream file(output_path);
    if (!file)
        throw runtime_error("无法打开输出文件: " + output_path);

    file << "t,x1,y1,x2,y2,x1d,y1d,x2d,y2d,kinetic_energy,potential_energy,total_energy,constraint_norm\n";
    file << scientific << setprecision(16);

    const Vector4d q0 = state.head<4>();
    const Vector4d qd0 = state.tail<4>();
    const double E0 = total_energy(params, q0, qd0);

    double max_energy_drift = 0.0;
    double max_constraint_norm = 0.0;
    double final_constraint_norm = 0.0;
    double t = 0.0;

    cout << "正在积分四连杆动力学（" << steps << " 步，dt=" << dt << " s）...\n";

    for (int step = 0; step <= steps; ++step) {
        const Vector4d q = state.head<4>();
        const Vector4d qd = state.tail<4>();
        const double T = kinetic_energy(params, qd);
        const double V = gravity_potential_energy(params, q);
        const double E = T + V;
        const double cnorm = constraint_norm(params, q);

        max_energy_drift = max(max_energy_drift, abs(E - E0));
        max_constraint_norm = max(max_constraint_norm, cnorm);
        final_constraint_norm = cnorm;

        if (step % record_every == 0) {
            file << t << ','
                 << q(0) << ',' << q(1) << ',' << q(2) << ',' << q(3) << ','
                 << qd(0) << ',' << qd(1) << ',' << qd(2) << ',' << qd(3) << ','
                 << T << ',' << V << ',' << E << ',' << cnorm << '\n';
        }

        if (step == steps)
            break;

        state = rk4_step(derivative, t, state, dt);
        t += dt;

        if (steps >= 10 && step % (steps / 10) == 0)
            cout << "  " << 100 * step / steps << "%\n";
    }

    cout << "四连杆动力学完成。\n";
    cout << scientific << setprecision(6);
    cout << "  初始总能量 E0 = " << E0 << " J\n";
    cout << "  最大能量漂移 = " << max_energy_drift << " J\n";
    cout << "  相对能量漂移 = " << max_energy_drift / abs(E0) << "\n";
    cout << "  最大约束违约 = " << max_constraint_norm << "\n";
    cout << "  末端约束违约 = " << final_constraint_norm << "\n";
    cout << fixed << setprecision(6);
    cout << "  结果已写入 " << output_path << "\n";
}
