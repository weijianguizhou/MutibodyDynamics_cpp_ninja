#include "composite_body.hpp"

double compute_composite_body_total_mechanical_energy(
    const CompositeBodyParams& params,
    const CompositeBodyProperties& properties,
    const Eigen::VectorXd& state)
{
    return compute_composite_body_kinetic_energy(properties, state) +
           compute_composite_body_gravity_potential_energy(params, properties, state);
}
