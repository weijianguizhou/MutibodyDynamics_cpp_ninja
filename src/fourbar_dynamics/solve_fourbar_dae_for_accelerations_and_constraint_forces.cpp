#include "fourbar_dynamics.hpp"

#include <stdexcept>

void solve_fourbar_dae_for_accelerations_and_constraint_forces(
    const FourBarParams& params,
    const Eigen::VectorXd& q,
    const Eigen::VectorXd& qd,
    Eigen::Vector4d& qdd,
    Eigen::Vector3d& lambda)
{
    const Eigen::Matrix4d M = compute_fourbar_mass_matrix(params);
    const Eigen::Vector4d h = compute_fourbar_generalized_force_vector(params);
    const Eigen::Matrix<double, 3, 4> C =
        compute_fourbar_constraint_jacobian_matrix(params, q);
    const Eigen::Vector3d epsilon =
        compute_fourbar_constraint_acceleration_vector(q, qd);

    Eigen::MatrixXd A = Eigen::MatrixXd::Zero(7, 7);
    A.topLeftCorner<4, 4>() = M;
    A.topRightCorner<4, 3>() = C.transpose();
    A.bottomLeftCorner<3, 4>() = C;

    Eigen::VectorXd rhs(7);
    rhs.head<4>() = h;
    rhs.tail<3>() = epsilon;

    Eigen::VectorXd solution;
    if (solve_linear_system_with_gauss_elimination(A, rhs, solution) != 0)
        throw std::runtime_error("四连杆 DAE 求解失败");

    qdd = solution.head<4>();
    lambda = solution.tail<3>();
}
