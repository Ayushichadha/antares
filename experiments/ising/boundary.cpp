// Open square or diamond J1-J2 Ising partition, truncated boundary MPS.
// Build g++ -O3 -march=native -std=c++17 boundary.cpp -llapack -lblas -o
// boundary. See strong.md for the corrected estimator and certificate export.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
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
    if (i + 1 == state.size()) {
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

double overlap(const vector<Tensor>& state, const vector<Tensor>& op,
               const vector<Tensor>& bra) {
  Vec carry{1.};
  for (size_t i = 0; i < state.size(); i++) {
    const auto& a = state[i];
    const auto& b = bra[i];
    auto m = apply(b.left, carry, a, op[i]);
    int rows = 2 * b.left, cols = a.right * op[i].right;
    Vec at(b.data.size());
    for (int j = 0; j < rows; j++)
      for (int k = 0; k < b.right; k++)
        at[k * rows + j] = b.data[j * b.right + k];
    carry.resize(b.right * cols);
    mm(b.right, rows, cols, at, m, carry);
  }
  return carry[0];
}
double boundary(int length, double t, double r, int chi) {
  auto state = strip(length, t, r, false);
  auto op = strip(length, t, r, true);
  double out = -length * log(2.);
  for (int j = 0; j < (length - 1) / 2; j++) out += 2 * sweep(state, op, chi);
  if (length % 2 == 0) out += log(overlap(state, op, state));
  if (!isfinite(out)) throw runtime_error("nonfinite estimate");
  return out;
}

#ifdef SCIPY_BLAS
#define dgelqf_ scipy_dgelqf_
#endif
extern "C" void dgelqf_(int*, int*, double*, int*, double*, double*, int*,
                        int*);

// Compute all row norm bounds by the same column recurrence. The seam
// twists the last vertical edge and both diagonals crossing the cut.
// In a growing diamond, every other row has two extra spins, integrated
// independently at the ends. The middle transfer has equal row widths.
Vec cylinders(int width, double t, double r, int q, int seam, bool diamond) {
  int n = 1 << q, mask = n - 1;
  auto shift = [=](int a) {
    return (((a * 2) & mask) | (a >> (q - 1))) ^ seam;
  };
  vector<int> group(n, -1), reps, count;
  for (int a = 0; a < n; a++) {
    if (group[a] >= 0) continue;
    int b = 0;
    for (int i = 0; i < q; i++) b = 2 * b + ((a >> i) & 1);
    if (diamond) b = shift(b);
    int g = reps.size();
    reps.push_back(a);
    int x = a;
    for (int i = 0; i < q; i += diamond ? 2 : 1) {
      group[x] = group[mask ^ x] = group[b] = group[mask ^ b] = g;
      x = shift(x);
      b = shift(b);
      if (diamond) {
        x = shift(x);
        b = shift(b);
      }
    }
  }
  int size = reps.size();
  count.resize(size);
  for (int k : group) count[k]++;
  auto weights = [](int d, double z) {
    Vec w(d + 1);
    for (int i = 0; i <= d; i++) w[i] = pow(1 + z, d - i) * pow(1 - z, i);
    return w;
  };
  Vec h = weights(q, t), diag = weights(2 * q, r);
  Vec end(size, 1.), mat(size * size), v(size), w(size), tmp(size);
  for (int i = 0; i < size; i++) {
    int a = reps[i], b = shift(a), c = (a >> 1) | (((a & 1) ^ seam) << (q - 1));
    if (diamond)
      for (int k = 0; k < q; k += 2) {
        auto spin = [=](int s) { return 2 * ((s >> k) & 1) - 1; };
        end[i] *= 1 + t * r * spin(a) * (spin(b) + spin(c)) +
                  r * r * spin(b) * spin(c);
      }
    v[i] = h[__builtin_popcount(a ^ b)] / n;
    w[i] = v[i] * end[i];
    for (int j = 0; j < n; j++) {
      mat[i * size + group[j]] +=
          v[i] * h[__builtin_popcount(a ^ j)] *
          diag[__builtin_popcount(b ^ j) + __builtin_popcount(a ^ shift(j))];
    }
  }
  // Normalize at each column. The unscaled trace can underflow even
  // when its q-th root is of moderate size.
  Vec ans(width + 1);
  double lv = 0, lw = 0;
  auto normalize = [](Vec& z) {
    double m = *max_element(z.begin(), z.end());
    if (!(m > 0) || !isfinite(m))
      throw runtime_error("trace outside numeric range");
    for (double& x : z) x /= m;
    return log(m);
  };
  for (int p = 1; p <= width; p++) {
    if (p > 1) {
      mm(size, size, 1, mat, v, tmp);
      v.swap(tmp);
      if (diamond) {
        mm(size, size, 1, mat, w, tmp);
        w.swap(tmp);
      }
    }
    lv += normalize(v);
    if (diamond) lw += normalize(w);
    for (int i = 0; i < size; i++)
      ans[p] += count[i] * (diamond && p < width ? w[i] * end[i] : v[i]);
    ans[p] = log(ans[p]) + (diamond && p < width ? lw : lv);
  }
  return ans;
}
Vec norm_limits(int length, double t, double r, int q, bool even,
                bool diamond) {
  int width = length - int(diamond);
  Vec z = cylinders(width, t, r, q, 0, diamond);
  if (even) {
    Vec twist = cylinders(width, t, r, q, 1, diamond);
    for (int p = 1; p <= width; p++)
      z[p] = max(z[p], twist[p]) + log1p(exp(-abs(z[p] - twist[p]))) - log(2.);
  }
  Vec B(length);
  for (int i = 1; i < length; i++) {
    int p = diamond ? 2 * min(i, length - i) - 1 : width;
    B[i] = exp(z[p] / q);
    if (!(B[i] > 0) || !isfinite(B[i])) throw runtime_error("cylinder range");
  }
  return B;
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
using State = vector<Tensor>;
State reflect(const State& s) {
  State out;
  for (auto it = s.rbegin(); it != s.rend(); ++it) {
    const auto& a = *it;
    out.emplace_back(a.right, 2, a.left);
    for (int i = 0; i < a.left; i++)
      for (int k = 0; k < 2; k++)
        for (int j = 0; j < a.right; j++)
          out.back().data[(2 * j + k) * a.left + i] =
              a.data[(2 * i + k) * a.right + j];
  }
  return out;
}
void dump_state(ostream& out, const State& s, double lambda) {
  out << lambda << '\n';
  for (const auto& a : s) {
    out << a.left << " " << a.right;
    for (double v : a.data) out << " " << v;
    out << "\n";
  }
}
// Embed a row of width p in a common width W. Each inactive spin averages
// independently. Between shared sites use the usual symmetric split. At
// either end carry the single new spin to the neighboring shared site.
State diamond_op(const State& full, int i, double t, double r) {
  int width = full.size(), level = min(i, width + 1 - i);
  int p = 2 * level - 1;
  if (p == width) return full;
  int start = (width - p) / 2, last = start + p - 1;
  bool grow = (i <= width / 2);
  State op;
  for (int k = 0; k < width; k++) {
    if (k < start - 1 || k > last + 1) {
      op.emplace_back(1, 4, 1);
      op.back().data.assign(4, .5);
    } else if (k == start - 1 || k == last + 1) {
      op.emplace_back(k < start ? 1 : 2, 4, k > last ? 1 : 2);
      for (int z = 0; z < 4; z++) {
        int h = grow ? z % 2 : z / 2;
        op.back().data[k < start ? 2 * z + h : 4 * h + z] = .5;
      }
    } else {
      if (k != start && k != last) {
        op.push_back(full[k]);
        continue;
      }
      int left = k == start ? 2 : 4, right = k == last ? 2 : 4;
      op.emplace_back(left, 4, right);
      for (int z = 0; z < 4; z++) {
        int x = 2 * (z / 2) - 1, y = 2 * (z % 2) - 1;
        auto link = [=](int h) {
          int s = 2 * h - 1;
          return sqrt(1 + t * s * (grow ? y : x)) *
                 (1 + r * s * (grow ? x : y));
        };
        for (int l = 0; l < left; l++)
          for (int j = 0; j < right; j++) {
            double v = (1 + t * x * y) * .5;
            // Obtain a single interior half-link from a full row end.
            v *= k == start
                     ? link(l)
                     : full.back().data[l * 4 + z] / ((1 + t * x * y) * .5);
            v *= k == last
                     ? link(j)
                     : full.front().data[z * 4 + j] / ((1 + t * x * y) * .5);
            op.back().data[(l * 4 + z) * right + j] = v;
          }
      }
    }
  }
  return op;
}

State identity_op(int width) {
  State op(width, Tensor(1, 4, 1));
  for (auto& a : op) a.data = {1., 0., 0., 1.};
  return op;
}
// Optional second pass. The product has bond at most 4 chi, so sweep one
// is untruncated in real arithmetic. Sweep back to truncate in a gauge
// with an orthonormal right environment.
double compress(State& state, const State& op, int chi, bool twice) {
  if (!twice) return sweep(state, op, chi);
  double a = sweep(state, op, max(8, 4 * chi));
  a += sweep(state, identity_op(state.size()), chi);
  state = reflect(state);
  return a;
}
State initial(int width, double t, double r, bool diamond) {
  if (!diamond) return strip(width, t, r, false);
  State state(width, Tensor(1, 2, 1));
  for (auto& a : state) a.data = {1., 1.};
  return state;
}
Bound bracket(double scale, double mid, double delta) {
  if (!(mid > 0) || !isfinite(mid) || !(delta >= 0) || !isfinite(scale))
    throw runtime_error("unresolved estimate");
  return {scale + log(mid), mid > delta ? scale + log(mid - delta) : -INFINITY,
          scale + log(mid + delta)};
}
// Accumulate a distance bound up to the middle row.
Bound bounded(int length, double t, double r, int chi, const Vec& B,
              bool diamond, bool twice) {
  int width = length - int(diamond), m = (length - 1) / 2;
  State state = initial(width, t, r, diamond), full = strip(width, t, r, true);
  double scale = -width * log(2.), e = 0;
  for (int i = 1; i <= m; i++) {
    State old = state, op = diamond ? diamond_op(full, i, t, r) : full;
    double a = compress(state, op, chi, twice), lambda = exp(a);
    scale += 2 * a;
    e = (B[i] * e + residual(old, op, state, lambda)) / lambda;
  }
  double mid = length % 2 ? 1. : overlap(state, full, state);
  return bracket(scale, mid, (2 * e + e * e) * (length % 2 ? 1. : B[m + 1]));
}

// Approximate the two ends using the same saved trajectory.
// The leading error is bilinear in residuals of the two trajectories.
Bound corrected(int length, double t, double r, int chi, const Vec& B,
                ostream* out, bool diamond, bool twice) {
  int N = length - 1;
  int width = length - int(diamond);
  State full = strip(width, t, r, true), state = initial(width, t, r, diamond);
  auto row = [&](int i) { return diamond ? diamond_op(full, i, t, r) : full; };
  vector<State> path{state};
  vector<double> norm(N, 0.), defect(N), error(N);
  if (out) *out << setprecision(17) << length << "\n";
  for (int i = 1; i < N; i++) {
    State old = state, op = row(i);
    double a = compress(state, op, chi, twice), lambda = exp(a);
    defect[i] = residual(old, op, state, lambda);
    norm[i] = norm[i - 1] + a;
    error[i] = (B[i] * error[i - 1] + defect[i]) / lambda;
    path.push_back(i % 2 ? reflect(state) : state);
    if (out) dump_state(*out, path.back(), lambda);
  }
  State identity = identity_op(width);
  double scale = norm[N / 2] + norm[(N - 1) / 2] + log(B[(N + 1) / 2]);
  double mid = 0., delta = 0.;
  for (int i = 0; i < N; i++) {
    int j = N - 1 - i;
    if (i <= j)
      mid += (i == j ? 1 : 2) * overlap(path[i], row(i + 1), path[j]) *
             exp(norm[i] + norm[j] - scale);
    if (!i) continue;
    j = N - i;
    if (i <= j)
      mid -= (i == j ? 1 : 2) * overlap(path[i], identity, path[j]) *
             exp(norm[i] + norm[j] - scale);
    delta += defect[i] * error[j] * exp(norm[i - 1] + norm[j] - scale);
  }
  return bracket(scale - width * log(2.), mid, delta);
}

int main(int argc, char** argv) try {
  if (argc < 7 || argc > 9)
    throw runtime_error("usage: boundary L t r chi reps mode [path|- [q]]");
  auto integer = [](string s) {
    size_t k;
    int v = stoi(s, &k);
    if (k != s.size()) throw runtime_error("expected integer");
    return v;
  };
  auto weight = [](string s) {
    size_t k;
    double v = stod(s, &k);
    if (k != s.size() || !(abs(v) < 1))
      throw runtime_error("weight outside (-1,1)");
    return v;
  };
  int n = integer(argv[1]), chi = integer(argv[4]), reps = integer(argv[5]);
  double t = weight(argv[2]), r = weight(argv[3]);
  string mode = argv[6];
  // Preserve the original 0/1 CLI. Additional named controls use the
  // same code path, including the even-sector cylinder.
  bool diamond = mode == "5" || mode == "6" || mode == "diamond-linear" ||
                 mode == "diamond-linear2";
  bool twice = mode == "4" || mode == "6" || mode == "linear2" ||
               mode == "diamond-linear2";
  bool quad = mode == "3" || mode == "4" || mode == "5" || mode == "6";
  if (!quad && mode != "0" && mode != "1" && mode != "2" && !diamond && !twice)
    throw runtime_error("unknown mode");
  int q = argc == 9 ? integer(argv[8]) : 6;
  if (n < 2 || n > 512 || chi < 1 || chi > 256 || reps < 1 || q < 2 || q > 16 ||
      q % 2 || (diamond && (n < 4 || n % 2)) ||
      (quad && static_cast<long long>(n) * n * chi * chi > 80000000))
    throw runtime_error("invalid size or trace power, or trajectory too large");
  ofstream out;
  if (argc >= 8 && string(argv[7]) != "-") {
    if (!quad || reps != 1)
      throw runtime_error("export needs corrected mode and one repetition");
    out.exceptions(ios::badbit | ios::failbit);
    out.open(argv[7]);
  }
  cout << setprecision(17);
  for (int i = 0; i < reps; i++) {
    auto start = chrono::steady_clock::now();
    if (mode == "0")
      cout << boundary(n, t, r, chi) << " ";
    else {
      auto B = norm_limits(n, t, r, q, mode != "1", diamond);
      auto z = quad ? corrected(n, t, r, chi, B, out.is_open() ? &out : nullptr,
                                diamond, twice)
                    : bounded(n, t, r, chi, B, diamond, twice);
      cout << z.estimate << " " << z.lo << " " << z.hi << " ";
    }
    cout
        << chrono::duration<double>(chrono::steady_clock::now() - start).count()
        << endl;
  }
  if (out.is_open()) out.close();
} catch (const exception& e) {
  cerr << e.what() << endl;
  return 1;
}
