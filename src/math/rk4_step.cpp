#include "math.hpp"

using Eigen::VectorXd;
using std::function;

VectorXd rk4_step(
    const function<VectorXd(double, const VectorXd&)>& derivative,
    double t,
    const VectorXd& state,
    double dt)
{
    const VectorXd k1 = derivative(t, state);
    const VectorXd k2 = derivative(t + 0.5 * dt, state + 0.5 * dt * k1);
    const VectorXd k3 = derivative(t + 0.5 * dt, state + 0.5 * dt * k2);
    const VectorXd k4 = derivative(t + dt, state + dt * k3);

    return state + dt / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
}
