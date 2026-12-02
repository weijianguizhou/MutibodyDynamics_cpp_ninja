#include "rotation_matrix.hpp"

#include <cmath>
#include <iomanip>
#include <iostream>

using Eigen::Matrix3d;
using Eigen::Vector3cd;
using Eigen::Vector3d;
using std::acos;
using std::cout;
using std::fixed;
using std::setprecision;

void print_dcm_checks()
{
    const Matrix3d A = dcm_from_basis_vectors();
    const Matrix3d I = Matrix3d::Identity();

    cout << fixed << setprecision(6);
    cout << "A_ij =\n" << A << "\n";
    cout << "||A^T A - I|| = "
              << (A.transpose() * A - I).norm() << "\n";
    cout << "det(A) = " << A.determinant() << "\n";
    cout << "||A^2 - A^T|| = "
              << (A * A - A.transpose()).norm() << "\n";
    cout << "||A^3 - I|| = "
              << (A * A * A - I).norm() << "\n";

    const Vector3cd eigenvalues =
        dcm_eigenvalues(A);
    cout << "特征值 =\n" << eigenvalues << "\n";

    const Vector3d axis =
        rotation_axis(A);
    const double angle =
        rotation_angle(A);

    cout << "转轴 n = (" << axis(0) << ", " << axis(1)
              << ", " << axis(2) << ")\n";
    cout << "转角 θ = " << angle * 180.0 / acos(-1.0) << "°\n";

    const Matrix3d R = rodrigues_matrix(axis, angle);
    cout << "||R(n, θ) - A|| = " << (R - A).norm() << "\n";
    cout << "A^T A = I ? "
              << (is_orthogonal(A) ? "是" : "否")
              << "\n";
}
