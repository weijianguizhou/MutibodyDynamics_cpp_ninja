#include "fourbar.hpp"

#include <cassert>

double compute_fourbar_gravity_potential_energy(
    const FourBarParams& params,
    const Eigen::VectorXd& q)
{
    assert(q.size() == 4);

    return params.m1 * params.g * q(1) + params.m2 * params.g * q(3);
}
