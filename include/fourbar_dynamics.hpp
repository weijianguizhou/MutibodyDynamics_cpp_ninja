#pragma once

#include <string>

#include <Eigen/Dense>

#include "fourbar.hpp"

// 报告第 3 节给定的初始状态与积分参数。
inline Eigen::VectorXd report_fourbar_initial_state()
{
    Eigen::VectorXd state(8);
    state << 1.0, 0.0, 1.28, 0.96,
             0.0, 1.0, 0.96, 0.72;
    return state;
}

inline constexpr double fourbar_dt = 1e-5;
inline constexpr double fourbar_t_end = 10.0;
inline constexpr double fourbar_record_interval = 0.01;

Eigen::Matrix4d mass_matrix(const FourBarParams& params);

Eigen::Vector4d generalized_force(const FourBarParams& params);

Eigen::Vector3d constraint_acceleration(
    const Eigen::VectorXd& q,
    const Eigen::VectorXd& qd);

double kinetic_energy(
    const FourBarParams& params,
    const Eigen::VectorXd& qd);

double total_energy(
    const FourBarParams& params,
    const Eigen::VectorXd& q,
    const Eigen::VectorXd& qd);

double constraint_norm(
    const FourBarParams& params,
    const Eigen::VectorXd& q);

void simulate_and_write_csv(
    const FourBarParams& params,
    const std::string& output_path);
