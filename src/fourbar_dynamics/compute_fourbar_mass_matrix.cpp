#include "fourbar_dynamics.hpp"

Eigen::Matrix4d compute_fourbar_mass_matrix(const FourBarParams& params)
{
    Eigen::Matrix4d M = Eigen::Matrix4d::Zero();
    M(0, 0) = params.m1;
    M(1, 1) = params.m1;
    M(2, 2) = params.m2;
    M(3, 3) = params.m2;
    return M;
}
