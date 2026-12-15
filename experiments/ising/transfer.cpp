// Exact (up to floating-point arithmetic) row transfer for an n by n Ising
// grid. Edge factors are (1 + t s_i s_j) on each side and (1 + r s_i s_j) on
// both diagonals of every cell. Spins have uniform reference measure. Fix the
// final spin of each complete row to +1 using global spin reversal.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <vector>

namespace {
inline double factor(int x, int y, double z) { return x == y ? 1 + z : 1 - z; }

// A and B denote old and new rows. Before column i, a word contains B[0:i]
// followed by A[i:n-1], with A[n-1]=0 implicit. A separate bit selects the
// value A[i-1] needed by the next diagonal. Zero represents spin +1.
void advance(const double* __restrict x, double* __restrict y, int L, int bit,
             double t, double r) {
  double w[2][2][2];
  for (int prev = 0; prev < 2; ++prev)
    for (int old = 0; old < 2; ++old)
      for (int out = 0; out < 2; ++out)
        w[prev][old][out] = 0.5 * factor(prev, old, r) * factor(old, out, t) *
                            factor(prev, out, t);

  for (int start = 0; start < L; start += 2 * bit) {
    for (int prev = 0; prev < 2; ++prev) {
      int base = start + prev * (bit / 2);
      for (int old = 0; old < 2; ++old) {
        const double* a = x + base + old * bit;
        double* b = y + base + old * L;
        double u = w[prev][old][0], v = w[prev][old][1];
        for (int j = 0; j < bit / 2; ++j) {
          b[j] = u * ((1 + r) * a[j] + (1 - r) * a[L + j]);
          b[bit + j] = v * ((1 - r) * a[j] + (1 + r) * a[L + j]);
        }
      }
    }
  }
}

double exact(int n, double t, double r) {
  const int L = 1 << (n - 1);
  std::vector<double> x(2 * L), y(2 * L), row(n);
  for (int k = 0; k < n; ++k)
    row[k] = std::pow(1 - t, k) * std::pow(1 + t, n - 1 - k) / L;
  for (int j = 0; j < L; ++j) x[j] = row[__builtin_popcount(j ^ (j >> 1))];

  double logz = 0;
  for (int j = 1; j < n; ++j) {
    // First column adds only a vertical edge.
    for (int k = 0; k < L; k += 2) {
      double v0 = 0.5 * x[k], v1 = 0.5 * x[k + 1];
      y[k] = v0 * (1 + t);
      y[k + 1] = v0 * (1 - t);
      y[k + L] = v1 * (1 - t);
      y[k + 1 + L] = v1 * (1 + t);
    }
    x.swap(y);
    for (int i = 1; i < n - 1; ++i) {
      advance(x.data(), y.data(), L, 1 << i, t, r);
      x.swap(y);
    }

    // Last column has A[n-1]=0. Fold outputs with B[n-1]=1 into their
    // complements, so the next row again has its high bit fixed to zero.
    for (int prev = 0; prev < 2; ++prev) {
      double p = 0.5 * (1 + t) * factor(prev, 0, t) * factor(prev, 0, r);
      double q = 0.5 * (1 - t) * factor(prev, 0, t) * factor(prev, 1, r);
      for (int k = prev * (L / 2); k < (prev + 1) * (L / 2); ++k) {
        int rev = L - 1 - k;
        y[k] = p * ((1 + r) * x[k] + (1 - r) * x[k + L]) +
               q * ((1 - r) * x[rev] + (1 + r) * x[rev + L]);
      }
    }
    x.swap(y);
    double mass = 0;
    for (int k = 0; k < L; ++k) mass += x[k];
    double norm = 1 / mass;
    for (int k = 0; k < L; ++k) x[k] *= norm;
    logz += std::log(mass);
  }
  return logz;
}
}  // namespace

int main(int argc, char** argv) {
  if (argc != 5) return 1;
  int n = std::atoi(argv[1]), reps = std::atoi(argv[4]);
  double t = std::atof(argv[2]), r = std::atof(argv[3]);
  if (n < 2 || n > 24 || reps < 1 || !(std::abs(t) < 1 && std::abs(r) < 1))
    return 1;
  std::cout << std::setprecision(17);
  for (int i = 0; i < reps; ++i) {
    auto start = std::chrono::steady_clock::now();
    double logz = exact(n, t, r);
    auto dt = std::chrono::steady_clock::now() - start;
    std::cout << logz << " " << std::chrono::duration<double>(dt).count()
              << "\n";
  }
}
