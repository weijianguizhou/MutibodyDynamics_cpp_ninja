#include "fourbar.hpp"

#include <cassert>

Eigen::MatrixXd build_fourbar_kkt_jacobian_matrix(
    const FourBarParams& params,
    const Eigen::VectorXd& z)
{
    assert(z.size() == 7);

    const Eigen::Vector4d q = z.head<4>();
    const Eigen::Vector3d lambda = z.tail<3>();
    const Eigen::Matrix<double, 3, 4> C =
        compute_fourbar_constraint_jacobian_matrix(params, q);

    Eigen::MatrixXd J = Eigen::MatrixXd::Zero(7, 7);
    J.topLeftCorner<4, 4>() = compute_fourbar_weighted_constraint_hessian(params, q, lambda);
    J.topRightCorner<4, 3>() = C.transpose();
    J.bottomLeftCorner<3, 4>() = C;
    return J;
}
