#include <filesystem>
#include <iomanip>
#include <iostream>

#include <Eigen/Dense>

#ifdef _WIN32
#include <windows.h>
#endif

#include "composite_body.hpp"
#include "fourbar.hpp"
#include "fourbar_dynamics.hpp"
#include "math.hpp"
#include "rotation_matrix.hpp"

int main()
{
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
#endif

    std::filesystem::create_directories("results");
    std::cout << std::fixed << std::setprecision(6);
    std::cout << "多体系统动力学课程报告程序\n";

    std::cout << "\n1. 验证反对称矩阵\n";
    std::cout << "请输入三个数：";
    double a = 0.0;
    double b = 0.0;
    double c = 0.0;
    if (!(std::cin >> a >> b >> c)) {
        std::cout << "输入无效。\n";
        return 1;
    }

    const Eigen::Vector3d v(a, b, c);
    std::cout << "对应的反对称矩阵为：\n"
              << compute_skew_symmetric_matrix(v) << "\n";

    std::cout << "\n2. 四连杆静力学\n";
    const FourBarParams fourbar_params;
    std::cout << "l1=" << fourbar_params.l1
              << ", l2=" << fourbar_params.l2
              << ", l3=" << fourbar_params.l3
              << ", l4=" << fourbar_params.l4
              << ", m1=" << fourbar_params.m1
              << ", m2=" << fourbar_params.m2
              << ", g=" << fourbar_params.g << "\n";
    solve_and_print_fourbar_static_equilibrium_points(fourbar_params);

    std::cout << "\n3. 四连杆动力学\n";
    simulate_fourbar_dynamics_and_write_csv(
        fourbar_params, "results/fourbar_dynamics.csv");

    std::cout << "\n4. 方向余弦矩阵验证\n";
    print_direction_cosine_matrix_checks();

    std::cout << "\n5. 组合体动力学\n";
    const CompositeBodyParams composite_params;
    std::cout << "H1=" << composite_params.H1
              << ", H2=" << composite_params.H2
              << ", R=" << composite_params.R
              << ", rho=" << composite_params.rho
              << ", g=" << composite_params.g
              << ", t_end=2 s\n";

    std::cout << "请输入初始位姿 q0 = [x, y, z, theta1, theta2, theta3]（弧度）：";
    Eigen::VectorXd q0(6);
    for (int i = 0; i < 6; ++i) {
        if (!(std::cin >> q0(i))) {
            std::cout << "输入无效。\n";
            return 1;
        }
    }

    std::cout << "请输入初始速度 qd0 = [xd, yd, zd, theta1d, theta2d, theta3d]：";
    Eigen::VectorXd qd0(6);
    for (int i = 0; i < 6; ++i) {
        if (!(std::cin >> qd0(i))) {
            std::cout << "输入无效。\n";
            return 1;
        }
    }

    Eigen::VectorXd initial_state(12);
    initial_state.head<6>() = q0;
    initial_state.tail<6>() = qd0;

    simulate_composite_body_dynamics_and_write_csv(
        composite_params, initial_state, "results/composite_dynamics.csv");

    return 0;
}
