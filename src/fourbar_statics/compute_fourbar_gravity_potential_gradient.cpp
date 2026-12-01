#include "fourbar.hpp"

#include <cassert>

Eigen::Vector4d compute_fourbar_gravity_potential_gradient(
    const FourBarParams& params,
    const Eigen::VectorXd& q)
{
    assert(q.size() == 4);
    (void)q;

    Eigen::Vector4d gradient;
    gradient << 0.0, params.m1 * params.g, 0.0, params.m2 * params.g;
    return gradient;
}
