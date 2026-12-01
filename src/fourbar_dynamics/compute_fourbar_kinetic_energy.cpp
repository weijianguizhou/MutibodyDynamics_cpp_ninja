#include "fourbar_dynamics.hpp"

double compute_fourbar_kinetic_energy(
    const FourBarParams& params,
    const Eigen::VectorXd& qd)
{
    return 0.5 * qd.dot(compute_fourbar_mass_matrix(params) * qd);
}
