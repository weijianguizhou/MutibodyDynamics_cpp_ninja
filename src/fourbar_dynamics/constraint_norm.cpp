#include "fourbar_dynamics.hpp"

using Eigen::VectorXd;

double constraint_norm(
    const FourBarParams& params,
    const VectorXd& q)
{
    return constraint_vector(params, q).norm();
}
