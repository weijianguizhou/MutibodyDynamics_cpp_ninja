#include "fourbar_dynamics.hpp"

#include <stdexcept>

using Eigen::Matrix;
using Eigen::Matrix4d;
using Eigen::MatrixXd;
using Eigen::Vector3d;
using Eigen::Vector4d;
using Eigen::VectorXd;
using std::runtime_error;

void solve_dae(
    const FourBarParams& params,
    const VectorXd& q,
    const VectorXd& qd,
    Vector4d& qdd,
    Vector3d& lambda)
{
    const Matrix4d M = mass_matrix(params);
    const Vector4d h = generalized_force(params);
    const Matrix<double, 3, 4> C =
        constraint_jacobian(params, q);
    const Vector3d epsilon =
        constraint_acceleration(q, qd);

    MatrixXd A = MatrixXd::Zero(7, 7);
    A.topLeftCorner<4, 4>() = M;
    A.topRightCorner<4, 3>() = C.transpose();
    A.bottomLeftCorner<3, 4>() = C;

    VectorXd rhs(7);
    rhs.head<4>() = h;
    rhs.tail<3>() = epsilon;

    VectorXd solution;
    if (gauss_solve(A, rhs, solution) != 0)
        throw runtime_error("四连杆 DAE 求解失败");

    qdd = solution.head<4>();
    lambda = solution.tail<3>();
}
