#include "math.hpp"

Eigen::Matrix3d compute_skew_symmetric_matrix(const Eigen::Vector3d& v)
{
    Eigen::Matrix3d m;
    m << 0.0, -v(2), v(1),
         v(2), 0.0, -v(0),
         -v(1), v(0), 0.0;
    return m;
}
