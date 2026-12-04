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
#include "dcm.hpp"

using Eigen::Vector3d;
using Eigen::VectorXd;
using std::cin;
using std::cout;
using std::fixed;
using std::setprecision;

int main()
{
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
#endif

    cout << fixed << setprecision(6);
    cout << "魏舟的多体系统动力学课程报告程序\n";

    cout << "\n1. 验证反对称矩阵\n";
    cout << "请输入三个数：";
    double a = 0.0;
    double b = 0.0;
    double c = 0.0;
    cin>>a>>b>>c;

    const Vector3d v(a, b, c);
    cout << "对应的反对称矩阵为：\n"
              << skew_matrix(v) << "\n";

    cout << "\n2. 四连杆静力学\n";
    const FourBarParams fourbar_params = report_fourbar_params();
    cout << "l1=" << fourbar_params.l1
              << ", l2=" << fourbar_params.l2
              << ", l3=" << fourbar_params.l3
              << ", l4=" << fourbar_params.l4
              << ", m1=" << fourbar_params.m1
              << ", m2=" << fourbar_params.m2
              << ", g=" << fourbar_params.g << "\n";
    const std::vector<VectorXd> equilibrium_points =
        solve_equilibrium_points(fourbar_params);
    print_equilibrium_points(fourbar_params, equilibrium_points);

    cout << "\n3. 四连杆动力学\n";
    simulate_and_write_csv(
        fourbar_params, "results/fourbar_dynamics.csv");

    cout << "\n4. 方向余弦矩阵验证\n";
    print_dcm_checks();

    cout << "\n5. 组合体动力学\n";
    const CompositeBodyParams composite_params = report_composite_params();
    cout << "H1=" << composite_params.H1
              << ", H2=" << composite_params.H2
              << ", R=" << composite_params.R
              << ", rho=" << composite_params.rho
              << ", g=" << composite_params.g
              << ", t_end=" << composite_t_end << " s\n";
    cout << "采用报告附录给定的初始状态。\n";

    const VectorXd initial_state = report_composite_initial_state();

    simulate_and_write_csv(
        composite_params, initial_state, "results/composite_dynamics.csv");

    return 0;
}
