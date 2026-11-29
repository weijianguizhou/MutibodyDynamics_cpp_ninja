#include "math.hpp"

#include <Eigen/Eigenvalues>
#include <Eigen/LU>

#include <algorithm>
#include <cmath>
#include <utility>

using Eigen::MatrixXd;
using Eigen::VectorXd;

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

int gauss_solve(const MatrixXd &A, const VectorXd &b, VectorXd &x, double tol)
{
    const int n = static_cast<int>(A.rows());
    if (A.cols() != n || b.size() != n)
        return 1;

    x.resize(n);
    if (n == 0)
        return 0;

    MatrixXd M = A;
    VectorXd rhs = b;

    for (int k = 0; k < n; k++) {
        int p = k;
        double maxAbs = std::abs(M(k, k));

        for (int i = k + 1; i < n; i++) {
            const double v = std::abs(M(i, k));
            if (v > maxAbs) {
                maxAbs = v;
                p = i;
            }
        }

        if (maxAbs <= tol)
            return 3;

        if (p != k) {
            M.row(k).swap(M.row(p));
            std::swap(rhs(k), rhs(p));
        }

        const double pivotVal = M(k, k);

        for (int i = k + 1; i < n; i++) {
            const double factor = M(i, k) / pivotVal;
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

        if (std::abs(M(i, i)) <= tol)
            return 3;

        x(i) = sum / M(i, i);
    }

    return 0;
}

Eigen::MatrixXd numeric_jacobian(const VecFn &f, const Eigen::VectorXd &x, double rel)
{
    return jacobian(f, x, rel);
}

bool newton_solve(const VecFn &residual, const MatFn &jacobian, VectorXd &x, int max_iter, double tol)
{
    for (int iter = 0; iter < max_iter; ++iter) {
        const VectorXd F = residual(x);
        if (F.norm() < tol)
            return true;

        const MatrixXd J = jacobian(x);
        const VectorXd rhs = -F;

        VectorXd dx;
        if (gauss_solve(J, rhs, dx) != 0)
            return false;

        x += dx;

        if (dx.norm() < 1e-14)
            break;
    }

    return residual(x).norm() < 1e-9;
}

namespace {

VectorXd cofactor_null_vector(const MatrixXd &C)
{
    const int nc = static_cast<int>(C.rows());
    const int nq = static_cast<int>(C.cols());
    VectorXd d(nq);

    for (int i = 0; i < nq; ++i) {
        MatrixXd minor(nc, nc);
        int col = 0;
        for (int j = 0; j < nq; ++j) {
            if (j == i)
                continue;
            minor.col(col) = C.col(j);
            ++col;
        }
        d(i) = ((i % 2 == 0) ? 1.0 : -1.0) * minor.determinant();
    }
    return d;
}

MatrixXd null_space_basis(const MatrixXd &C, double tol)
{
    const int nq = static_cast<int>(C.cols());
    if (C.rows() == 0)
        return MatrixXd::Identity(nq, nq);

    Eigen::FullPivLU<MatrixXd> lu(C);
    lu.setThreshold(tol);
    return lu.kernel();
}

} // namespace

SecondOrderResult second_order_test(const MatrixXd &C, const MatrixXd &H, double tol)
{
    SecondOrderResult result;
    const int nq = static_cast<int>(C.cols());
    const int nc = static_cast<int>(C.rows());

    if (H.rows() != nq || H.cols() != nq)
        return result;

    // 报告代码的一维情形：nq = nc + 1，用余子式构造零空间向量 d。
    if (nc > 0 && nq == nc + 1) {
        const VectorXd d = cofactor_null_vector(C);
        if (d.norm() > tol) {
            result.one_dimensional = true;
            result.q = d.dot(H * d);

            if (result.q > tol)
                result.type = SecondOrderType::Minimum;
            else if (result.q < -tol)
                result.type = SecondOrderType::Maximum;
            else
                result.type = SecondOrderType::Inconclusive;

            return result;
        }
    }

    // 高维（或余子式退化）情形：用零空间基 Z 的约化 Hessian。
    const MatrixXd Z = null_space_basis(C, tol);
    if (Z.cols() == 0)
        return result; // 零空间为空，二阶判据不适用

    MatrixXd M = Z.transpose() * H * Z;
    M = 0.5 * (M + M.transpose());

    Eigen::SelfAdjointEigenSolver<MatrixXd> eig(M);
    if (eig.info() != Eigen::Success)
        return result;

    result.eigenvalues = eig.eigenvalues();

    const double scale = (std::max)(1.0, result.eigenvalues.cwiseAbs().maxCoeff());
    const double threshold = tol * scale;

    bool has_positive = false;
    bool has_negative = false;
    bool has_zero = false;

    for (int i = 0; i < result.eigenvalues.size(); ++i) {
        const double value = result.eigenvalues(i);
        if (value > threshold)
            has_positive = true;
        else if (value < -threshold)
            has_negative = true;
        else
            has_zero = true;
    }

    if (has_positive && !has_negative && !has_zero)
        result.type = SecondOrderType::Minimum;
    else if (has_negative && !has_positive && !has_zero)
        result.type = SecondOrderType::Maximum;
    else if (has_positive && has_negative)
        result.type = SecondOrderType::Saddle;
    else
        result.type = SecondOrderType::Inconclusive;

    return result;
}

const char *to_string(SecondOrderType type)
{
    switch (type) {
    case SecondOrderType::Minimum:
        return "严格局部极小值";
    case SecondOrderType::Maximum:
        return "严格局部极大值";
    case SecondOrderType::Saddle:
        return "鞍点";
    case SecondOrderType::Inconclusive:
        return "无法判定";
    }
    return "无法判定";
}
