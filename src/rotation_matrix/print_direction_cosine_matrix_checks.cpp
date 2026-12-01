#include "rotation_matrix.hpp"

#include <cmath>
#include <iomanip>
#include <iostream>

void print_direction_cosine_matrix_checks()
{
    const Eigen::Matrix3d A = build_direction_cosine_matrix_from_basis_vectors();
    const Eigen::Matrix3d I = Eigen::Matrix3d::Identity();

    std::cout << std::fixed << std::setprecision(6);
    std::cout << "A_ij =\n" << A << "\n";
    std::cout << "||A^T A - I|| = "
              << (A.transpose() * A - I).norm() << "\n";
    std::cout << "det(A) = " << A.determinant() << "\n";
    std::cout << "||A^2 - A^T|| = "
              << (A * A - A.transpose()).norm() << "\n";
    std::cout << "||A^3 - I|| = "
              << (A * A * A - I).norm() << "\n";

    const Eigen::Vector3cd eigenvalues =
        compute_direction_cosine_matrix_eigenvalues(A);
    std::cout << "特征值 =\n" << eigenvalues << "\n";

    const Eigen::Vector3d axis =
        compute_rotation_axis_from_direction_cosine_matrix(A);
    const double angle =
        compute_rotation_angle_from_direction_cosine_matrix(A);

    std::cout << "转轴 n = (" << axis(0) << ", " << axis(1)
              << ", " << axis(2) << ")\n";
    std::cout << "转角 θ = " << angle * 180.0 / std::acos(-1.0) << "°\n";

    const Eigen::Matrix3d R = build_rodrigues_rotation_matrix(axis, angle);
    std::cout << "||R(n, θ) - A|| = " << (R - A).norm() << "\n";
    std::cout << "A^T A = I ? "
              << (check_direction_cosine_matrix_is_orthogonal(A) ? "是" : "否")
              << "\n";
}
