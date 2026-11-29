#include "Model/model.hpp"

#include <cassert>

Eigen::VectorXd IModel::residual(const Eigen::VectorXd &x) const
{
    const int nq_ = nq();
    const int nc_ = nc();
    assert(x.size() == nq_ + nc_);

    const Eigen::VectorXd q = x.head(nq_);
    const Eigen::VectorXd lambda = x.tail(nc_);

    Eigen::VectorXd F(nq_ + nc_);
    F.head(nq_) = potential_gradient(q) + constraint_jacobian(q).transpose() * lambda;

    if (nc_ > 0)
        F.tail(nc_) = constraint(q);

    return F;
}

Eigen::MatrixXd IModel::jacobian(const Eigen::VectorXd &x) const
{
    const int nq_ = nq();
    const int nc_ = nc();
    assert(x.size() == nq_ + nc_);

    const Eigen::VectorXd q = x.head(nq_);
    const Eigen::VectorXd lambda = x.tail(nc_);
    const Eigen::MatrixXd C = constraint_jacobian(q);

    Eigen::MatrixXd J = Eigen::MatrixXd::Zero(nq_ + nc_, nq_ + nc_);
    J.topLeftCorner(nq_, nq_) = weighted_hessian(q, lambda);

    if (nc_ > 0) {
        J.topRightCorner(nq_, nc_) = C.transpose();
        J.bottomLeftCorner(nc_, nq_) = C;
    }

    return J;
}
