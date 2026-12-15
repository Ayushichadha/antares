// Open homogeneous J1-J2 Ising partition, truncated boundary MPS.
// Build g++ -O3 -march=native -std=c++17 boundary.cpp -llapack -lblas -o
// boundary Run OPENBLAS_NUM_THREADS=1 ./boundary L t r chi reps check_residual
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using Vec = vector<double>;
#ifdef SCIPY_BLAS
#define dsyev_ scipy_dsyev_
#define dgemm_ scipy_dgemm_
#endif
extern "C" {
void dsyev_(const char*, const char*, int*, double*, int*, double*, double*,
            int*, int*);
void dgemm_(const char*, const char*, int*, int*, int*, const double*,
            const double*, int*, const double*, int*, const double*, double*,
            int*);
}

// Row-major M = A B or A B^T.
void mm(int m, int k, int n, const Vec& a, const Vec& b, Vec& c,
        bool transpose = false) {
  const double one = 1, zero = 0;
  int ldb = transpose ? k : n;
  dgemm_(transpose ? "T" : "N", "N", &n, &m, &k, &one, b.data(), &ldb, a.data(),
         &k, &zero, c.data(), &n);
}
Vec eigen(Vec& a, int n) {
  int status = 0, len = 64 * n;
  Vec vals(n), work(len);
  // LAPACK columns become orthonormal rows, ordered by ascending eigenvalue.
  dsyev_("V", "U", &n, a.data(), &n, vals.data(), work.data(), &len, &status);
  if (status) throw runtime_error("eigendecomposition failure");
  return vals;
}
struct Tensor {
  int left, right;
  Vec data;
  Tensor(int l, int dim, int r) : left(l), right(r), data(l * dim * r) {}
};

// Initial horizontal MPS or matrix-product operator of the symmetric row
// transfer.
vector<Tensor> strip(int length, double t, double r, bool op) {
  int d = op ? 4 : 2;
  Vec a(d * d);
  for (int i = 0; i < d; i++)
    for (int j = 0; j < d; j++) {
      int x = 2 * (i / 2) - 1, y = 2 * (i % 2) - 1, xp = 2 * (j / 2) - 1,
          yp = 2 * (j % 2) - 1;
      a[i * d + j] = sqrt(1 + t * y * yp);
      if (op)
        a[i * d + j] *=
            sqrt(1 + t * x * xp) * (1 + r * x * yp) * (1 + r * y * xp);
    }
  auto vals = eigen(a, d);
  for (int i = 0; i < d * d; i++) a[i] *= sqrt(abs(vals[i / d]));
  vector<Tensor> out;
  out.reserve(length);
  for (int j = 0; j < length; j++) {
    int l = (j == 0 ? 1 : d), u = (j == length - 1 ? 1 : d);
    out.emplace_back(l, d, u);
    auto& core = out.back().data;
    for (int p = 0; p < l; p++)
      for (int z = 0; z < d; z++) {
        double v =
            op ? (1 + t * (2 * (z / 2) - 1) * (2 * (z % 2) - 1)) * .5 : 1.;
        if (l > 1) v *= a[p * d + z] * (vals[p] < 0 ? -1. : 1.);
        for (int q = 0; q < u; q++)
          core[(p * d + z) * u + q] = v * (u > 1 ? a[q * d + z] : 1.);
      }
  }
  return out;
}

// Carry[b,p,a] * A[a,x,c] * W[p,x,y,q] -> m[(b,y),(q,c)].
Vec apply(int b, const Vec& carry, const Tensor& a, const Tensor& w) {
  const int l = a.left, c = a.right, p = w.left, q = w.right;
  Vec u(2 * b * p * c), m(2 * b * q * c);
  mm(b * p, l, 2 * c, carry, a.data, u);
  for (int i = 0; i < b; i++)
    for (int j = 0; j < p * 2; j++)
      for (int k = 0; k < q * 2; k++) {
        const double v = w.data[j * 2 * q + k];
        const double* x = u.data() + (i * 2 * p + j) * c;
        double* y = m.data() + (i * 2 * q + k) * c;
        for (int r = 0; r < c; r++) y[r] += v * x[r];
      }
  return m;
}

double sweep(vector<Tensor>& state, const vector<Tensor>& op, int chi) {
  Vec carry{1.}, parity{1.};
  int b = 1;
  double lognorm = 0;
  for (size_t i = 0; i < state.size(); i++) {
    auto m = apply(b, carry, state[i], op[i]);
    int rows = 2 * b, cols = state[i].right * op[i].right;
    int rank = min({rows, cols, chi});
    Tensor rev(rank, 2, b);
    if (cols == 1) {
      double sq = 0;
      for (double v : m) sq += v * v;
      lognorm = .5 * log(sq);
      for (int j = 0; j < rows; j++)
        rev.data[(j % 2) * b + j / 2] = m[j] / sqrt(sq);
    } else {
      Vec gram(rows * rows), basis(rank * rows);
      mm(rows, cols, rows, m, m, gram, true);
      // The leading singular subspace decomposes by global spin parity.
      Vec even(b * b), odd(b * b), next(rank);
      for (int p = 0; p < b; p++)
        for (int q = 0; q < b; q++) {
          int pos = (2 * p) * rows + 2 * q;
          double same =
              .5 * (gram[pos] + parity[p] * parity[q] * gram[pos + rows + 1]);
          double diff =
              .5 * (parity[q] * gram[pos + 1] + parity[p] * gram[pos + rows]);
          even[p * b + q] = same + diff;
          odd[p * b + q] = same - diff;
        }
      auto pe = eigen(even, b), po = eigen(odd, b);
      int e = b - 1, o = b - 1;
      for (int k = 0; k < rank; k++) {
        bool pos = o < 0 || (e >= 0 && pe[e] >= po[o]);
        next[k] = pos ? 1 : -1;
        const double* v = pos ? &even[(e--) * b] : &odd[(o--) * b];
        for (int j = 0; j < b; j++) {
          double u = v[j] * sqrt(.5);
          basis[k * rows + 2 * j] = rev.data[(k * 2) * b + j] = u;
          basis[k * rows + 2 * j + 1] = rev.data[(k * 2 + 1) * b + j] =
              u * parity[j] * next[k];
        }
      }
      parity = move(next);
      carry.resize(rank * cols);
      mm(rank, rows, cols, basis, m, carry);
    }
    state[i] = move(rev);
    b = rank;
  }
  reverse(state.begin(), state.end());
  return lognorm;
}

double center(const vector<Tensor>& state, const vector<Tensor>& op) {
  Vec carry{1.};
  for (size_t i = 0; i < state.size(); i++) {
    const auto& a = state[i];
    auto m = apply(a.left, carry, a, op[i]);
    int rows = 2 * a.left, cols = a.right * op[i].right;
    Vec at(a.data.size());
    for (int j = 0; j < rows; j++)
      for (int k = 0; k < a.right; k++)
        at[k * rows + j] = a.data[j * a.right + k];
    carry.resize(a.right * cols);
    mm(a.right, rows, cols, at, m, carry);
  }
  return carry[0];
}
double boundary(int length, double t, double r, int chi) {
  auto state = strip(length, t, r, false);
  auto op = strip(length, t, r, true);
  double out = -length * log(2.);
  for (int j = 0; j < (length - 1) / 2; j++) out += 2 * sweep(state, op, chi);
  if (length % 2 == 0) out += log(center(state, op));
  if (!isfinite(out)) throw runtime_error("nonfinite estimate");
  return out;
}

#ifdef SCIPY_BLAS
#define dgelqf_ scipy_dgelqf_
#endif
extern "C" void dgelqf_(int*, int*, double*, int*, double*, double*, int*,
                        int*);

double trace_bound(int length, double t, double r) {
  // Width-six periodic cylinder, T symmetric gives ||T||_2^6 <= tr(T^6).
  const int q = 6, n = 1 << q, mask = n - 1;
  auto shift = [=](int i) { return ((i << 1) & mask) | (i >> (q - 1)); };
  auto weight = [=](int i, int j, double t) {
    int k = __builtin_popcount(i ^ j);
    return pow(1 + t, q - k) * pow(1 - t, k);
  };
  Vec v(n), T(n * n), tmp(n);
  for (int i = 0; i < n; i++) {
    v[i] = weight(i, shift(i), t) / n;
    for (int j = 0; j < n; j++)
      T[i * n + j] = v[i] * weight(i, j, t) * weight(i, shift(j), r) *
                     weight(shift(i), j, r);
  }
  for (int k = 1; k < length; k++) {
    mm(n, n, 1, T, v, tmp);
    v.swap(tmp);
  }
  double sum = 0;
  for (double z : v) sum += z;
  return pow(sum, 1. / q);
}

// Norm of T * previous - lambda * next, with next reflected back.
// Build the difference MPS one site at a time, discarding isometric prefixes by
// QR.
double residual(const vector<Tensor>& prev, const vector<Tensor>& op,
                const vector<Tensor>& next, double lambda) {
  Vec u{1.}, v{1.};
  int rank = 1;
  for (size_t i = 0; i < prev.size(); i++) {
    const auto& a = prev[i];
    const auto& b = next[prev.size() - 1 - i];
    const auto& w = op[i];
    int m = a.left * w.left, n = a.right * w.right, d = b.left;
    Vec f(m * 2 * n), g(b.right * 2 * d);
    for (int x = 0; x < 2; x++)
      for (int p = 0; p < w.left; p++)
        for (int j = 0; j < w.right * 2; j++) {
          double c = w.data[(p * 2 + x) * (2 * w.right) + j];
          for (int k = 0; k < a.left; k++) {
            double* out = f.data() + (p * a.left + k) * 2 * n + j * a.right;
            const double* in = a.data.data() + (k * 2 + x) * a.right;
            for (int h = 0; h < a.right; h++) out[h] += c * in[h];
          }
        }
    for (int j = 0; j < b.right; j++)
      for (int k = 0; k < 2 * d; k++) {
        g[j * 2 * d + k] = b.data[((k % d) * 2 + k / d) * b.right + j];
      }
    int rows = rank * 2, cols = n + d;
    Vec left(rows * n), right(rows * d);
    mm(rank, m, 2 * n, u, f, left);
    mm(rank, b.right, 2 * d, v, g, right);
    if (i + 1 == prev.size()) {
      double sq = 0;
      for (int j = 0; j < rows; j++) {
        double e = left[j] - lambda * right[j];
        sq += e * e;
      }
      return sqrt(sq);
    }
    Vec block(rows * cols);
    for (int j = 0; j < rows; j++) {
      copy_n(&left[j * n], n, &block[j * cols]);
      copy_n(&right[j * d], d, &block[j * cols + n]);
    }
    rank = min(rows, cols);
    int status = 0, len = 64 * cols;
    Vec work(len), tau(rank);
    // Row-major QR via LQ of the column-major transpose.
    dgelqf_(&cols, &rows, block.data(), &cols, tau.data(), work.data(), &len,
            &status);
    if (status) throw runtime_error("QR failure");
    u.resize(rank * n);
    v.resize(rank * d);
    for (int j = 0; j < rank; j++) {
      fill_n(&block[j * cols], j, 0.);
      copy_n(&block[j * cols], n, &u[j * n]);
      copy_n(&block[j * cols + n], d, &v[j * d]);
    }
  }
  throw runtime_error("empty state");
}
struct Bound {
  double estimate, lo, hi;
};
Bound bounded(int length, double t, double r, int chi) {
  auto state = strip(length, t, r, false);
  auto op = strip(length, t, r, true);
  double scale = -length * log(2.), B = trace_bound(length, t, r), e = 0;
  for (int j = 0; j < (length - 1) / 2; j++) {
    auto prev = state;
    double a = sweep(state, op, chi), lambda = exp(a);
    scale += 2 * a;
    e = (B * e + residual(prev, op, state, lambda)) / lambda;
  }
  double center_value = length % 2 ? 1. : center(state, op);
  double delta = (2 * e + e * e) * (length % 2 ? 1. : B);
  if (!(center_value > 0)) throw runtime_error("nonpositive overlap");
  return {scale + log(center_value),
          center_value > delta ? scale + log(center_value - delta) : -INFINITY,
          scale + log(center_value + delta)};
}
int main(int argc, char** argv) {
  if (argc != 7) return 1;
  bool check = atoi(argv[6]) != 0;
  const int n = atoi(argv[1]), chi = atoi(argv[4]), reps = atoi(argv[5]);
  const double t = atof(argv[2]), r = atof(argv[3]);
  if (n < 2 || n > 512 || chi < 1 || chi > 256 || reps < 1 || abs(t) >= 1 ||
      abs(r) >= 1)
    return 1;
  cout << setprecision(17);
  for (int i = 0; i < reps; i++) {
    auto start = chrono::steady_clock::now();
    if (!check) {
      double val = boundary(n, t, r, chi);
      cout << val << " "
           << chrono::duration<double>(chrono::steady_clock::now() - start)
                  .count()
           << endl;
      continue;
    }
    auto z = bounded(n, t, r, chi);
    cout
        << z.estimate << " " << z.lo << " " << z.hi << " "
        << chrono::duration<double>(chrono::steady_clock::now() - start).count()
        << endl;
  }
}
