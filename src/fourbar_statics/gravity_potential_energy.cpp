#include "fourbar.hpp"

using Eigen::VectorXd;

double gravity_potential_energy(
    const FourBarParams& params,
    const VectorXd& q)
{
    return params.m1 * params.g * q(1) + params.m2 * params.g * q(3);
}
