#include "fourbar.hpp"

#include <iomanip>
#include <iostream>
#include <vector>

//避免命名污染
using Eigen::Matrix;
using Eigen::Matrix4d;
using Eigen::Vector3d;
using Eigen::Vector4d;
using Eigen::VectorXd;
using std::cout;
using std::fixed;
using std::setprecision;
using std::size_t;
using std::vector;

void print_equilibrium_points(
    const FourBarParams& params,
    const vector<VectorXd>& solutions)
{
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
