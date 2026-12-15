// Untruncated transfer on the open diamond in Zheng et al. arXiv:2610.25270v2,
// Fig. 1. L even, N=L^2/2, H=-sum_NN s_i s_j + g sum_NNN s_i s_j.
// Rotate to ordinary rows of widths 1,3,...,L-1,L-1,...,3,1.  Accumulate
// raw moments of H using double precision. Reflection and spin flip are exact.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
struct Moments {
  double z, e, q;  // unnormalised 1, H, H^2
};
struct Factor {
  double u, w;
  Factor(double cost, double T) : u(cost), w(std::exp(-u / T)) {}
  Moments operator()(Moments a) const {
    return {w * a.z, w * (a.e + u * a.z), w * (a.q + u * (2 * a.e + u * a.z))};
  }
};
inline Moments operator+(Moments a, Moments b) {
  return {a.z + b.z, a.e + b.e, a.q + b.q};
}
inline Moments operator*(Moments a, Moments b) {
  return {a.z * b.z, a.e * b.z + a.z * b.e,
          a.q * b.z + 2 * a.e * b.e + a.z * b.q};
}
int spin(int word, int bit) { return 1 - 2 * ((word >> bit) & 1); }

// Replace A[i] with B[j] in place. B[j] interacts with A[i] and the
// other diagonal neighbour (when present), with A[i+1] and with B[j-1].
// In a growing row j=i+2. At the central join j=i+1 and the B[j-1]
// term is already included in the reflected row, so omit it.
void advance(std::vector<Moments>& state, int m, int i, bool grow, double g,
             double T) {
  int stride = 1 << i;
  for (int offset = 0; offset < int(state.size()); offset += 2 * stride) {
    int side = i + 1 == m - 1 ? 1 : spin(offset, i + 1);
    int diag = i + 2 == m ? 0 : (i + 2 == m - 1 ? 1 : spin(offset, i + 2));
    int prev_bit = i ? i - 1 : m;
    int step = grow ? std::max(1, stride / 2) : stride;
    for (int b = offset; b < offset + stride; b += step) {
      double v = -side + g * diag - (grow ? spin(b, prev_bit) : 0);
      Factor pp(v + g, T), mp(v - g, T), pm(-v - g, T), mm(-v + g, T);
      for (int a = b; a < b + step; ++a) {
        Moments pos = state[a], neg = state[a + stride];
        state[a] = pp(pos) + mp(neg);
        state[a + stride] = pm(pos) + mm(neg);
      }
    }
  }
}

// Input row A[0..m-1] with A[m-1]=+1. Insert B[0],B[1], then replace
// all A except the fixed last spin. Fold the two signs of B[m+1] using
// global spin reversal, producing the same representation for m+2.
std::vector<Moments> grow_row(const std::vector<Moments>& row, int m, double g,
                              double T) {
  int n = 1 << (m - 1);
  std::vector<Moments> work(4 * n), out(4 * n);
  for (int a = 0; a < n; ++a) {
    int a0 = spin(a, 0), a1 = m == 1 ? 0 : spin(a, 1);
    for (int j = 0; j < 4; ++j) {
      int b0 = spin(j, 0), b1 = spin(j, 1);
      double h = g * (a0 * b0 + a1 * b1) - (a0 + b0) * b1;
      work[a + j * n] = Factor(h, T)(row[a]);
    }
  }
  for (int i = 0; i < m - 1; ++i) advance(work, m, i, true, g, T);
  for (int b = 0; b < 4 * n; ++b) {
    int a = (b >> 2) + (b & 3) * n;  // B[2..m],B[0],B[1]
    int last = spin(b, m);
    out[b] = Factor(g - last, T)(work[a]) +
             Factor(-g - last, T)(work[4 * n - 1 - a]);
  }
  return out;
}

void solve(int L, double g, double T) {
  auto start = std::chrono::steady_clock::now();
  std::vector<Moments> row(1, {1, 0, 0});
  int m = L - 1, n = 1 << (m - 1);
  for (int i = 1; i < m; i += 2) row = grow_row(row, i, g, T);
  // The lower half has identical within-row factors. Only introduce
  // interactions between the two central rows, without duplicating the
  // horizontal interactions of the new row.
  std::vector<Moments> work(2 * n);
  for (int a = 0; a < n; ++a) {
    double h = -spin(a, 0) + g * spin(a, 1);
    work[a] = Factor(h, T)(row[a]);
    work[a + n] = Factor(-h, T)(row[a]);
  }
  for (int i = 0; i < m - 2; ++i) advance(work, m, i, false, g, T);
  long double Z = 0, E = 0, Q = 0;
  // B[1..m-2],A[m-2],B[0] remain. Sum over B[m-1] then reflect.
  Factor pp(g - 1, T), mp(-g - 1, T), pm(1 - g, T), mm(1 + g, T);
  for (int b = 0; b < n; ++b) {
    int a = (b >> 1) + (b & 1) * n;
    Moments pos = work[a], neg = work[a + n / 2];
    Moments term =
        (pp(pos) + mp(neg)) * row[b] + (pm(pos) + mm(neg)) * row[n - 1 - b];
    Z += term.z;
    E += term.e;
    Q += term.q;
  }
  int N = L * L / 2;
  long double logZ = std::log(2 * Z), energy = E / Z;
  long double heat = (Q / Z - energy * energy) / (T * T);
  long double shift = N * std::log(2.L) +
                      (L - 1) * (L - 1) * std::log(std::cosh(1.L / T)) +
                      L * (L - 2) * std::log(std::cosh((long double)g / T));
  if (!std::isfinite(logZ + heat + energy))
    throw std::runtime_error("overflow");
  double sec =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
          .count();
  std::cout << std::setprecision(17) << L << ',' << g << ',' << T << ',' << logZ
            << ',' << energy / N << ',' << heat / N << ',' << logZ - shift
            << ',' << sec << '\n';
}
}  // namespace
int main(int argc, char** argv) try {
  if (argc != 4) throw std::runtime_error("usage: diamond L g T");
  int L = std::stoi(argv[1]);
  double g = std::stod(argv[2]), T = std::stod(argv[3]);
  if (L < 4 || L > 24 || L % 2 || !(T > 0))
    throw std::runtime_error("require even L in [4,24] and T>0");
  solve(L, g, T);
} catch (const std::exception& e) {
  std::cerr << e.what() << '\n';
  return 1;
}
