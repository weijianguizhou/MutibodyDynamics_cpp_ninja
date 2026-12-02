#include "fourbar_dynamics.hpp"

using Eigen::VectorXd;

double kinetic_energy(
    const FourBarParams& params,
    const VectorXd& qd)
{
    return 0.5 * qd.dot(mass_matrix(params) * qd);
}
