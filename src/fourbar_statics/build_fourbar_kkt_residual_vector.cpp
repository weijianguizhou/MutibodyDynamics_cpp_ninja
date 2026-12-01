#include "fourbar.hpp"

#include <cassert>

Eigen::VectorXd build_fourbar_kkt_residual_vector(
    const FourBarParams& params,
    const Eigen::VectorXd& z)
{
    assert(z.size() == 7);

    const Eigen::Vector4d q = z.head<4>();
    const Eigen::Vector3d lambda = z.tail<3>();
    const Eigen::Matrix<double, 3, 4> C =
        compute_fourbar_constraint_jacobian_matrix(params, q);

    Eigen::VectorXd F(7);
    F.head<4>() = compute_fourbar_gravity_potential_gradient(params, q) + C.transpose() * lambda;
    F.tail<3>() = compute_fourbar_constraint_vector(params, q);
    return F;
}
