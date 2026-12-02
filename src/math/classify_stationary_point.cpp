#include "math.hpp"

using Eigen::MatrixXd;
using Eigen::VectorXd;

SecondOrderResult classify_stationary_point(
    const MatrixXd& constraint_jacobian,
    const MatrixXd& weighted_hessian,
    double tolerance)
{
    SecondOrderResult result;

    const int nq = static_cast<int>(constraint_jacobian.cols());
    const int nc = static_cast<int>(constraint_jacobian.rows());

    if (weighted_hessian.rows() != nq || weighted_hessian.cols() != nq)
        return result;

    if (nc <= 0 || nq != nc + 1)
        return result;

    VectorXd direction(nq);
    for (int i = 0; i < nq; ++i) {
        MatrixXd minor(nc, nc);
        int col = 0;
        for (int j = 0; j < nq; ++j) {
            if (j == i)
                continue;
            minor.col(col) = constraint_jacobian.col(j);
            ++col;
        }
        direction(i) = ((i % 2 == 0) ? 1.0 : -1.0) * minor.determinant();
    }

    if (direction.norm() <= tolerance)
        return result;

    result.q = direction.dot(weighted_hessian * direction);

    if (result.q > tolerance)
        result.type = SecondOrderType::Minimum;
    else if (result.q < -tolerance)
        result.type = SecondOrderType::Maximum;

    return result;
}
