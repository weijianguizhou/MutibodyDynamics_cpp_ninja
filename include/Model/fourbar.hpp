#pragma once

#include <string>
#include <vector>

#include <Eigen/Dense>

#include "Model/model.hpp"
//基本参数
struct FourBarParams
{
    double l1 = 1.0;
    double l2 = 1.0;
    double l3 = 1.2;
    double l4 = 2.0;
    double m1 = 1.0;
    double m2 = 1.0;
    double g = -9.8;
};

// 广义坐标 q = [x1, y1, x2, y2]，约束数 nc = 3。
class FourBar : public IModel
{
public:
    explicit FourBar(const FourBarParams &params = FourBarParams{});

    int nq() const override;
    int nc() const override;
    std::string name() const override;

    Eigen::VectorXd constraint(const Eigen::VectorXd &q) const override;
    Eigen::MatrixXd constraint_jacobian(const Eigen::VectorXd &q) const override;

    double potential(const Eigen::VectorXd &q) const override;
    Eigen::VectorXd potential_gradient(const Eigen::VectorXd &q) const override;
    Eigen::MatrixXd weighted_hessian(const Eigen::VectorXd &q,
                                     const Eigen::VectorXd &lambda) const override;

    std::vector<Eigen::VectorXd> initial_guesses() const override;

    const FourBarParams &params() const { return params_; }

private:
    FourBarParams params_;
};
