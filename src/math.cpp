#include "math.hpp"

Eigen::Matrix3d skew(const Eigen::Vector3d &v)
{
    Eigen::Matrix3d mat;
    double vx = v(0);
    double vy = v(1);
    double vz = v(2);

    mat << 0.0, -vz, vy,
        vz, 0.0, -vx,
        -vy, vx, 0.0;
    return mat;
}

Eigen::MatrixXd numeric_jacobian(const VecFn &f, const Eigen::VectorXd &x, double rel)
{
    return jacobian(f, x, rel);
}
