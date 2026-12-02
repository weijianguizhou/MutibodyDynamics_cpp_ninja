#include "fourbar.hpp"

#include <cassert>

using Eigen::Vector3d;
using Eigen::VectorXd;

Vector3d constraint_vector(
    const FourBarParams& params,
    const VectorXd& q)
{
    assert(q.size() == 4);

    const double x1 = q(0);
    const double y1 = q(1);
    const double x2 = q(2);
    const double y2 = q(3);

    Vector3d c;
    c << x1 * x1 + y1 * y1 - params.l1 * params.l1,
        (x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1) - params.l2 * params.l2,
        (x2 - params.l4) * (x2 - params.l4) + y2 * y2 - params.l3 * params.l3;
    return c;
}
