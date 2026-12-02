#include "composite_body.hpp"

using Eigen::VectorXd;

double total_energy(
    const CompositeBodyParams& params,
    const CompositeBodyProperties& properties,
    const VectorXd& state)
{
    return kinetic_energy(properties, state) +
           gravity_potential_energy(params, properties, state);
}
