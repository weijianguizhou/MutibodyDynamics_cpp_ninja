#include "composite_body.hpp"

#include "math.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

using Eigen::Matrix;
using Eigen::MatrixXd;
using Eigen::Vector3d;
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
    const CompositeBodyParams& params,
    const VectorXd& initial_state,
    const string& output_path)
{
    constexpr double dt = composite_dt;
    constexpr double t_end = composite_t_end;
    constexpr double record_interval = composite_record_interval;

    const int steps = static_cast<int>(llround(t_end / dt));
    const int record_every = static_cast<int>(llround(record_interval / dt));

    const CompositeBodyProperties properties =
        mass_properties(params);

    VectorXd state = initial_state;

    const auto derivative = [&params, &properties](double, const VectorXd& y) {
        const Vector3d theta = y.segment<3>(3);
        const Vector3d theta_dot = y.segment<3>(9);

        const Matrix<double, 6, 6> M =
            mass_matrix(properties, theta);
        const Matrix<double, 6, 1> h =
            rhs(params, properties, theta, theta_dot);

        const MatrixXd M_dynamic = M;
        const VectorXd h_dynamic = h;

        VectorXd qdd;
        if (gauss_solve(M_dynamic, h_dynamic, qdd) != 0)
            throw runtime_error("组合体质量矩阵求解失败");

        VectorXd dydt(12);
        dydt.segment<3>(0) = y.segment<3>(6);
        dydt.segment<3>(3) = theta_dot;
        dydt.segment<3>(6) = qdd.head<3>();
        dydt.segment<3>(9) = qdd.tail<3>();
        return dydt;
    };

    const fs::path path(output_path);
    if (!path.parent_path().empty())
        fs::create_directories(path.parent_path());

    ofstream file(output_path);
    if (!file)
        throw runtime_error("无法打开输出文件: " + output_path);

    file << "t,x,y,z,theta1,theta2,theta3,xd,yd,zd,theta1d,theta2d,theta3d,"
            "kinetic_energy,potential_energy,total_energy\n";
    file << scientific << setprecision(16);

    const double E0 =
        total_energy(params, properties, state);

    double max_energy_drift = 0.0;
    double t = 0.0;

    cout << fixed << setprecision(6);
    cout << "组合体质量特性：\n";
    cout << "  m1 = " << properties.m1 << " kg\n";
    cout << "  m2 = " << properties.m2 << " kg\n";
    cout << "  m  = " << properties.m << " kg\n";
    cout << "  zC = " << properties.zC << " m\n";
    cout << "  Jt = " << properties.Jt << " kg·m^2\n";
    cout << "  Jz = " << properties.Jz << " kg·m^2\n";
    cout << "正在积分组合体动力学（" << steps << " 步，dt=" << dt << " s）...\n";

    for (int step = 0; step <= steps; ++step) {
        const double T =
            kinetic_energy(properties, state);
        const double V =
            gravity_potential_energy(params, properties, state);
        const double E = T + V;
        max_energy_drift = max(max_energy_drift, abs(E - E0));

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

        state = rk4_step(derivative, t, state, dt);
        t += dt;

        if (steps >= 10 && step % (steps / 10) == 0)
            cout << "  " << 100 * step / steps << "%\n";
    }

    cout << "组合体动力学完成。\n";
    cout << scientific << setprecision(6);
    cout << "  初始总能量 E0 = " << E0 << " J\n";
    cout << "  最大能量漂移 = " << max_energy_drift << " J\n";
    cout << "  相对能量漂移 = " << max_energy_drift / abs(E0) << "\n";
    cout << fixed << setprecision(6);
    cout << "  结果已写入 " << output_path << "\n";
}
