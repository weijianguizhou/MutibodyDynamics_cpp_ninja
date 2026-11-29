#include "Model/fourbar.hpp"

#include <cassert>

using Eigen::MatrixXd;
using Eigen::VectorXd;

FourBar::FourBar(const FourBarParams &params)
    : params_(params)
{
}

int FourBar::nq() const
{
    return 4;
}

int FourBar::nc() const
{
    return 3;
}

std::string FourBar::name() const
{
    return "四连杆机构";
}

VectorXd FourBar::constraint(const VectorXd &q) const
{
    assert(q.size() == 4);

    const double x1 = q(0), y1 = q(1), x2 = q(2), y2 = q(3);

    VectorXd c(3);
    c << x1 * x1 + y1 * y1 - params_.l1 * params_.l1,
        (x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1) - params_.l2 * params_.l2,
        (x2 - params_.l4) * (x2 - params_.l4) + y2 * y2 - params_.l3 * params_.l3;
    return c;
}

MatrixXd FourBar::constraint_jacobian(const VectorXd &q) const
{
    assert(q.size() == 4);

    const double x1 = q(0), y1 = q(1), x2 = q(2), y2 = q(3);

    MatrixXd C(3, 4);
    C << 2.0 * x1, 2.0 * y1, 0.0, 0.0,
        2.0 * (x1 - x2), 2.0 * (y1 - y2), 2.0 * (x2 - x1), 2.0 * (y2 - y1),
        0.0, 0.0, 2.0 * (x2 - params_.l4), 2.0 * y2;
    return C;
}

double FourBar::potential(const VectorXd &q) const
{
    assert(q.size() == 4);
    return params_.m1 * params_.g * q(1) + params_.m2 * params_.g * q(3);
}

VectorXd FourBar::potential_gradient(const VectorXd &q) const
{
    assert(q.size() == 4);
    (void)q;

    VectorXd fx(4);
    fx << 0.0, params_.m1 * params_.g, 0.0, params_.m2 * params_.g;
    return fx;
}

MatrixXd FourBar::weighted_hessian(const VectorXd &q, const VectorXd &lambda) const
{
    assert(q.size() == 4);
    assert(lambda.size() == 3);
    (void)q;

    MatrixXd H = MatrixXd::Zero(4, 4);

    // c1 = x1^2 + y1^2 - l1^2  ->  H_c1 = diag(2, 2, 0, 0)
    H(0, 0) += 2.0 * lambda(0);
    H(1, 1) += 2.0 * lambda(0);

    // c2 = (x2-x1)^2 + (y2-y1)^2 - l2^2
    H(0, 0) += 2.0 * lambda(1);
    H(2, 2) += 2.0 * lambda(1);
    H(1, 1) += 2.0 * lambda(1);
    H(3, 3) += 2.0 * lambda(1);
    H(0, 2) -= 2.0 * lambda(1);
    H(2, 0) -= 2.0 * lambda(1);
    H(1, 3) -= 2.0 * lambda(1);
    H(3, 1) -= 2.0 * lambda(1);

    // c3 = (x2-l4)^2 + y2^2 - l3^2  ->  H_c3 = diag(0, 0, 2, 2)
    H(2, 2) += 2.0 * lambda(2);
    H(3, 3) += 2.0 * lambda(2);

    return H;
}

std::vector<VectorXd> FourBar::initial_guesses() const
{
    std::vector<VectorXd> guesses;

    VectorXd q0(4);
    q0 << 0.5, 0.9, 1.4, 1.0;
    guesses.push_back(q0);

    q0 << 0.5, -0.9, 1.4, -1.0;
    guesses.push_back(q0);

    q0 << 0.3, 1.0, 1.1, 1.1;
    guesses.push_back(q0);

    q0 << 0.3, -1.0, 1.1, -1.1;
    guesses.push_back(q0);

    return guesses;
}
