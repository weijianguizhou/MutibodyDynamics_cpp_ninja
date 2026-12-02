#include "fourbar.hpp"

#include <cassert>

using Eigen::Matrix;
using Eigen::MatrixXd;
using Eigen::Vector3d;
using Eigen::Vector4d;
using Eigen::VectorXd;

MatrixXd kkt_jacobian(
    const FourBarParams& params,
    const VectorXd& z)
{
    assert(z.size() == 7);

    const Vector4d q = z.head<4>();
    const Vector3d lambda = z.tail<3>();
    const Matrix<double, 3, 4> C =
        constraint_jacobian(params, q);

    MatrixXd J = MatrixXd::Zero(7, 7);
    J.topLeftCorner<4, 4>() = weighted_constraint_hessian(params, q, lambda);
    J.topRightCorner<4, 3>() = C.transpose();
    J.bottomLeftCorner<3, 4>() = C;
    return J;
}
