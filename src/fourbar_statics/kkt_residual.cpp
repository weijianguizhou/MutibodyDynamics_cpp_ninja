#include "fourbar.hpp"

#include <cassert>

using Eigen::Matrix;
using Eigen::Vector3d;
using Eigen::Vector4d;
using Eigen::VectorXd;

VectorXd kkt_residual(
    const FourBarParams& params,
    const VectorXd& z)
{
    assert(z.size() == 7);

    const Vector4d q = z.head<4>();
    const Vector3d lambda = z.tail<3>();
    const Matrix<double, 3, 4> C =
        constraint_jacobian(params, q);

    VectorXd F(7);
    F.head<4>() = gravity_potential_gradient(params, q) + C.transpose() * lambda;
    F.tail<3>() = constraint_vector(params, q);
    return F;
}
