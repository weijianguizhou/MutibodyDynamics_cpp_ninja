#include "fourbar_dynamics.hpp"

double compute_fourbar_total_mechanical_energy(
    const FourBarParams& params,
    const Eigen::VectorXd& q,
    const Eigen::VectorXd& qd)
{
    return compute_fourbar_kinetic_energy(params, qd) +
           compute_fourbar_gravity_potential_energy(params, q);
}
