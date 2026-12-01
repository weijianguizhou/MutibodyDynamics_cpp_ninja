#include "math.hpp"

#include <cmath>
#include <utility>

int solve_linear_system_with_gauss_elimination(
    const Eigen::MatrixXd& A,
    const Eigen::VectorXd& b,
    Eigen::VectorXd& x,
    double tolerance)
{
    const int n = static_cast<int>(A.rows());
    if (A.cols() != n || b.size() != n)
        return 1;

    x.resize(n);
    if (n == 0)
        return 0;

    Eigen::MatrixXd M = A;
    Eigen::VectorXd rhs = b;

    for (int k = 0; k < n; ++k) {
        int pivot_row = k;
        double pivot_abs = std::abs(M(k, k));

        for (int i = k + 1; i < n; ++i) {
            const double value = std::abs(M(i, k));
            if (value > pivot_abs) {
                pivot_abs = value;
                pivot_row = i;
            }
        }

        if (pivot_abs <= tolerance)
            return 3;

        if (pivot_row != k) {
            M.row(k).swap(M.row(pivot_row));
            std::swap(rhs(k), rhs(pivot_row));
        }

        const double pivot = M(k, k);
        for (int i = k + 1; i < n; ++i) {
            const double factor = M(i, k) / pivot;
            if (factor == 0.0)
                continue;

            M.row(i).segment(k, n - k) -= factor * M.row(k).segment(k, n - k);
            rhs(i) -= factor * rhs(k);
        }
    }

    for (int i = n - 1; i >= 0; --i) {
        double sum = rhs(i);
        for (int j = i + 1; j < n; ++j)
            sum -= M(i, j) * x(j);

        if (std::abs(M(i, i)) <= tolerance)
            return 3;

        x(i) = sum / M(i, i);
    }

    return 0;
}
