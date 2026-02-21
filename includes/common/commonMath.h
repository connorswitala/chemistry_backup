#ifndef COMMONMATH_H
#define COMMONMATH_H

#include <cmath>

// Linear interpolation function
double lerp(double y0, double x0, double y1, double x1, double x) {
    return (y0 * (x1 - x) + y1 * (x - x0)) / (x1 - x0);
}

// Creates and identity matrix
inline std::vector<double> identity(int n) {
    std::vector<double> res(n * n, 0.0); 
    for (int i = 0; i < n; ++i) {
        res[i * n + i] = 1.0;
    }
    return res;
}

// Subtracts mat 2 from mat1. Same size square matrix only.
inline void matmat_sub(const double* mat1, const double* mat2, double* res, int& n) {
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            res[i * n + j] = mat1[i * n + j] - mat2[i * n + j];
        }
    }

}

// Multiplies a constant through a matrix. Square matrix only.
inline void const_mat_mult(const double& c, const double* mat, double* res, int& n) {

    for (int i = 0; i < n; ++i) 
        res[i] = c * mat[i];
}

// Solve Ax = B. 
// n = number of rows in A. 
// m = number of columns in B
inline void matrix_divide(double* A, const double* B, double* X, int n, int m) {
    // Copy A because LU is in-place
    std::vector<double> LU(A, A + n * n);

    // Pivot vector: row permutations
    std::vector<int> piv(n);
    for (int i = 0; i < n; ++i) piv[i] = i;

    // Tolerance for detecting singular pivots
    const double eps = 1e-14; // you can scale this by norm(A) if you want

    // LU factorization with partial pivoting (Doolittle)
    for (int k = 0; k < n; ++k) {
        // Find pivot row (max abs in column k from rows k..n-1)
        int p = k;
        double amax = std::abs(LU[k * n + k]);
        for (int i = k + 1; i < n; ++i) {
            double v = std::abs(LU[i * n + k]);
            if (v > amax) { amax = v; p = i; }
        }

        if (amax < eps) {
            throw std::runtime_error("matrix_divide_pivot: near-singular pivot encountered.");
        }

        // Swap rows in LU and update pivot record
        if (p != k) {
            for (int j = 0; j < n; ++j)
                std::swap(LU[p * n + j], LU[k * n + j]);
            std::swap(piv[p], piv[k]);
        }

        // Elimination
        const double pivot = LU[k * n + k];
        for (int i = k + 1; i < n; ++i) {
            LU[i * n + k] /= pivot;                 // L(i,k)
            const double lik = LU[i * n + k];
            for (int j = k + 1; j < n; ++j)
                LU[i * n + j] -= lik * LU[k * n + j];
        }
    }

    // Temporary vectors
    std::vector<double> bp(n, 0.0); // permuted rhs column
    std::vector<double> y(n, 0.0);

    for (int col = 0; col < m; ++col) {
        // Apply row permutation to B: bp[i] = B[piv[i], col]
        for (int i = 0; i < n; ++i)
            bp[i] = B[piv[i] * m + col];

        // Forward substitution: L y = bp  (L has 1s on diagonal)
        for (int i = 0; i < n; ++i) {
            double sum = bp[i];
            for (int j = 0; j < i; ++j)
                sum -= LU[i * n + j] * y[j];
            y[i] = sum;
        }

        // Backward substitution: U x = y
        for (int i = n - 1; i >= 0; --i) {
            double sum = y[i];
            for (int j = i + 1; j < n; ++j)
                sum -= LU[i * n + j] * X[j * m + col];
            const double diag = LU[i * n + i];
            if (std::abs(diag) < eps) {
                throw std::runtime_error("matrix_divide_pivot: near-singular diagonal in U.");
            }
            X[i * m + col] = sum / diag;
        }
    }
}

inline double norm_L2(const std::vector<double>& U_old,
                        const std::vector<double>& U_new,
                        const std::vector<double>& S_new,
                        double dt)
{
    const int NEQ = U_old.size();
    double norm2 = 0.0;

    for (int i = 0; i < NEQ; ++i) {
        double Ri = U_new[i] - U_old[i] - dt * S_new[i];
        norm2 += Ri * Ri;
    }

    return std::sqrt(norm2);
}


#endif