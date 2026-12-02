#include "fourbar.hpp"

#include <cassert>

using Eigen::VectorXd;

double gravity_potential_energy(
    const FourBarParams& params,
    const VectorXd& q)
{
    assert(q.size() == 4);

    return params.m1 * params.g * q(1) + params.m2 * params.g * q(3);
}
