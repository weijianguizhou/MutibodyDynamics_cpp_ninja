#pragma once

#include <string>
#include <vector>

#include <Eigen/Dense>

// 抽象模型接口：只描述“模型是什么”，不关心怎么求解。
class IModel
{
public:
    virtual ~IModel() = default;

    virtual int nq() const = 0; // 广义坐标数
    virtual int nc() const = 0; // 约束数
    virtual std::string name() const = 0;

    virtual Eigen::VectorXd constraint(const Eigen::VectorXd &q) const = 0;
    virtual Eigen::MatrixXd constraint_jacobian(const Eigen::VectorXd &q) const = 0;

    virtual double potential(const Eigen::VectorXd &q) const = 0;
    virtual Eigen::VectorXd potential_gradient(const Eigen::VectorXd &q) const = 0;

    // L_xx = f_xx + sum lambda_i c_i,xx
    virtual Eigen::MatrixXd weighted_hessian(const Eigen::VectorXd &q,
                                             const Eigen::VectorXd &lambda) const = 0;

    virtual std::vector<Eigen::VectorXd> initial_guesses() const = 0;

    // KKT 残差与雅可比，通用实现
    Eigen::VectorXd residual(const Eigen::VectorXd &x) const;
    Eigen::MatrixXd jacobian(const Eigen::VectorXd &x) const;
};
