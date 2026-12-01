#include "fourbar_dynamics.hpp"

#include <cassert>

Eigen::Vector3d compute_fourbar_constraint_acceleration_vector(
    const Eigen::VectorXd& q,
    const Eigen::VectorXd& qd)
{
    assert(q.size() == 4);
    assert(qd.size() == 4);
    (void)q;

    const double x1d = qd(0);
    const double y1d = qd(1);
    const double x2d = qd(2);
    const double y2d = qd(3);

    Eigen::Vector3d epsilon;
    epsilon << -2.0 * (x1d * x1d + y1d * y1d),
        -2.0 * ((x1d - x2d) * (x1d - x2d) + (y1d - y2d) * (y1d - y2d)),
        -2.0 * (x2d * x2d + y2d * y2d);
    return epsilon;
}
