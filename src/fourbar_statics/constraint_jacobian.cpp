#include "fourbar.hpp"

#include <cassert>

using Eigen::Matrix;
using Eigen::VectorXd;

Matrix<double, 3, 4> constraint_jacobian(
    const FourBarParams& params,
    const VectorXd& q)
{
    assert(q.size() == 4);

    const double x1 = q(0);
    const double y1 = q(1);
    const double x2 = q(2);
    const double y2 = q(3);

    Matrix<double, 3, 4> C;
    C << 2.0 * x1, 2.0 * y1, 0.0, 0.0,
        2.0 * (x1 - x2), 2.0 * (y1 - y2), 2.0 * (x2 - x1), 2.0 * (y2 - y1),
        0.0, 0.0, 2.0 * (x2 - params.l4), 2.0 * y2;
    return C;
}
