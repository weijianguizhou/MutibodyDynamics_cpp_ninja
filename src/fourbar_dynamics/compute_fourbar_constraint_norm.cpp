#include "fourbar_dynamics.hpp"

double compute_fourbar_constraint_norm(
    const FourBarParams& params,
    const Eigen::VectorXd& q)
{
    return compute_fourbar_constraint_vector(params, q).norm();
}
