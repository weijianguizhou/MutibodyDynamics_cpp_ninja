#include "fourbar_dynamics.hpp"

using Eigen::VectorXd;

double total_energy(
    const FourBarParams& params,
    const VectorXd& q,
    const VectorXd& qd)
{
    return kinetic_energy(params, qd) +
           gravity_potential_energy(params, q);
}
