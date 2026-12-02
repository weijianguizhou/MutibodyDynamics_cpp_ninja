#include "fourbar.hpp"

#include <cassert>

using Eigen::Matrix4d;
using Eigen::Vector3d;
using Eigen::VectorXd;

Matrix4d weighted_constraint_hessian(
    const FourBarParams& params,
    const VectorXd& q,
    const Vector3d& lambda)
{
    assert(q.size() == 4);
    (void)params;
    (void)q;

    const double l1 = lambda(0);
    const double l2 = lambda(1);
    const double l3 = lambda(2);

    Matrix4d H;
    H << 2.0 * (l1 + l2), 0.0, -2.0 * l2, 0.0,
        0.0, 2.0 * (l1 + l2), 0.0, -2.0 * l2,
        -2.0 * l2, 0.0, 2.0 * (l2 + l3), 0.0,
        0.0, -2.0 * l2, 0.0, 2.0 * (l2 + l3);
    return H;
}
