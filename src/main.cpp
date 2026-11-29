#include <cstddef>
#include <iomanip>
#include <iostream>
#include <vector>

#include <windows.h>

#include <Eigen/Dense>

#include "math.hpp"
#include "Model/fourbar.hpp"

using Eigen::MatrixXd;
using Eigen::VectorXd;

int main()
{
    SetConsoleOutputCP(CP_UTF8);

    std::cout << "这是我的多体系统动力学大作业。\n";
    std::cout << "下面验证反对称矩阵构建算法，请输入三个数：";

    double a = 0.0, b = 0.0, c = 0.0;
    std::cin >> a >> b >> c;

    Eigen::Vector3d v(a, b, c);
    Eigen::Matrix3d tilde_v = skew(v);
    std::cout << "对应的斜对称矩阵为：\n"
              << tilde_v << "\n";

    // --------------------------------------------------------
    // 四连杆静力学分析
    // --------------------------------------------------------
    FourBar model;
    const FourBarParams &p = model.params();

    std::cout << "\n" << model.name() << "静力学分析\n";
    std::cout << "l1=" << p.l1 << ", l2=" << p.l2 << ", l3=" << p.l3
              << ", l4=" << p.l4 << ", m1=" << p.m1 << ", m2=" << p.m2
              << ", g=" << p.g << "\n\n";

    const std::vector<VectorXd> guesses = model.initial_guesses();
    std::vector<VectorXd> solutions;

    constexpr int max_solutions = 8;
    constexpr double dedup_tol = 1e-6;

    for (const VectorXd &q0 : guesses) {
        VectorXd x(q0.size() + model.nc());
        x.head(model.nq()) = q0;
        x.tail(model.nc()).setOnes();

        const VecFn residual = [&model](const VectorXd &xx) {
            return model.residual(xx);
        };
        const MatFn jacobian = [&model](const VectorXd &xx) {
            return model.jacobian(xx);
        };

        if (!newton_solve(residual, jacobian, x, 100, 1e-10))
            continue;

        bool is_new = true;
        for (const VectorXd &s : solutions) {
            if ((x - s).norm() < dedup_tol) {
                is_new = false;
                break;
            }
        }

        if (is_new && static_cast<int>(solutions.size()) < max_solutions)
            solutions.push_back(x);
    }

    std::cout << "共找到 " << solutions.size() << " 个驻点解：\n";
    std::cout << std::setprecision(10);

    for (std::size_t k = 0; k < solutions.size(); ++k) {
        const VectorXd &x = solutions[k];
        const VectorXd q = x.head(model.nq());
        const VectorXd lam = x.tail(model.nc());

        const double f = model.potential(q);
        const MatrixXd C = model.constraint_jacobian(q);
        const MatrixXd H = model.weighted_hessian(q, lam);

        const SecondOrderResult second = second_order_test(C, H);

        std::cout << "\n解 " << k + 1 << "：\n";
        std::cout << "  (x1, y1) = (" << q(0) << ", " << q(1) << ")\n";
        std::cout << "  (x2, y2) = (" << q(2) << ", " << q(3) << ")\n";
        std::cout << "  (lambda1, lambda2, lambda3) = ("
                  << lam(0) << ", " << lam(1) << ", " << lam(2) << ")\n";
        std::cout << "  势能 f = " << f << "\n";

        if (second.one_dimensional) {
            std::cout << "  二阶判据 Q = " << second.q
                      << "  ->  " << to_string(second.type) << "\n";
        } else {
            std::cout << "  二阶判据特征值 = " << second.eigenvalues.transpose()
                      << "  ->  " << to_string(second.type) << "\n";
        }
    }

    return 0;
}
