#include "math.hpp"

Eigen::VectorXd advance_state_by_one_rk4_step(
    const std::function<Eigen::VectorXd(double, const Eigen::VectorXd&)>& derivative,
    double t,
    const Eigen::VectorXd& state,
    double dt)
{
    const Eigen::VectorXd k1 = derivative(t, state);
    const Eigen::VectorXd k2 = derivative(t + 0.5 * dt, state + 0.5 * dt * k1);
    const Eigen::VectorXd k3 = derivative(t + 0.5 * dt, state + 0.5 * dt * k2);
    const Eigen::VectorXd k4 = derivative(t + dt, state + dt * k3);

    return state + dt / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
}
