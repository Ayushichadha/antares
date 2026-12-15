// Homogeneous open crossed grid. Gaussian first two moments, with the far
// tails constrained by exact transfer on short cylinders. See cylinder.md.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using Vec = vector<double>;
using Block = array<double, 16>;

double pf(const Block& a) { return a[1] * a[11] - a[2] * a[7] + a[3] * a[6]; }
Block adj(const Block& a) {
  return {0,     -a[11], a[7], -a[6], a[11], 0,     -a[3], a[2],
          -a[7], a[3],   0,    -a[1], a[6],  -a[2], a[1],  0};
}
// Pf of the joint eight-port block minus the product of the two four-port
// Pfaffians, expanded according to the number of inter-face pairings.
double cov(const Block& a, const Block& b, const Block& c) {
  double out = 0;
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++) {
      double x = 0, y = 0;
      for (int k = 0; k < 4; k++) {
        x += a[4 * i + k] * c[4 * k + j];
        y += c[4 * i + k] * b[4 * k + j];
      }
      out -= .5 * x * y;
    }
  for (int i = 1; i < 4; i++) {
    int j = i % 3 + 1, k = j % 3 + 1;
    auto minor = [&](int p, int q, int h) {
      return c[h + p] * c[h + 4 + q] - c[h + q] * c[h + 4 + p];
    };
    out += minor(0, i, 0) * minor(j, k, 8) + minor(j, k, 0) * minor(0, i, 8);
  }
  return out;
}

struct Slot {
  int dir, id;
  double w;
};
struct Gaussian {
  double base, mu, var, M;
};
Gaussian moments(int n, double t, double r) {
  int cells = (n - 1) * (n - 1);
  double l = .25 * log1p(8 * r * r / pow(1 - r * r, 2));
  double delta = tanh(l), u = r * (1 - delta) / (1 - delta * r * r);
  double base = cells * (log(cosh(l)) + log1p(-delta * r * r));
  // Each directed bond contributes two consecutive ports.
  vector<vector<Slot>> slots(n * n);
  vector<int> faces;
  int size = 0;
  auto bond = [&](int x, int y, int dir, double w) {
    slots[x].push_back({dir, size++, w});
    slots[y].push_back({dir + 4, size++, 1.});
  };
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++) {
      int p = i * n + j;
      if (j + 1 < n) bond(p, p + 1, 0, t);
      if (i + 1 < n) bond(p, p + n, 2, t);
      if (j + 1 < n && i + 1 < n && r != 0) {
        faces.push_back(size);
        bond(p, p + n + 1, 1, u);
        bond(p + 1, p + n, 3, u);
      }
    }
  int w = 4;
  for (auto& row : slots)
    for (auto a : row)
      for (auto b : row) w = max(w, (a.id | 1) - (b.id & ~1) + 1);
  Vec data(size_t(size) * w);
  for (int i = 0; i < size; i += 2) data[size_t(i) * w + 1] = -1;
  for (auto& row : slots)
    for (auto a : row)
      for (auto b : row)
        if (a.id < b.id)
          data[size_t(a.id) * w + b.id - a.id] =
              (a.dir < b.dir ? 1. : -1.) * a.w * b.w;

  // Eliminate two consecutive ports per pivot, retaining the band factors.
  for (int p = 0; p < size; p += 2) {
    double* x = data.data() + size_t(p) * w;
    double* y = x + w - 1;
    double h = x[1];
    if (!(h < 0)) throw runtime_error("bad Gaussian pivot");
    base += log(-h);
    int end = min(w, size - p);
    for (int i = 2; i < end; i++) {
      if (!x[i] && !y[i]) continue;
      double d = x[i] / h, f = y[i] / h;
      double* out = x + size_t(i) * (w - 1);
      for (int j = i + 1; j < end; j++) out[j] += f * x[j] - d * y[j];
    }
  }
  if (faces.empty()) return {base, 0, 0, 0};
  // Recover the inverse on the band. Keep the off-band row recurrence
  // coefficients in data for a second pass, skipping their exact zeros.
  struct Coeff {
    int index;
    double a, b;
  };
  vector<vector<Coeff>> coeff(size / 2);
  Vec band(data.size());
  Vec a(w), b(w);
  for (int p = size - 2; p >= 0; p -= 2) {
    const double* x = data.data() + size_t(p) * w;
    const double* y = x + w - 1;
    double h = x[1];
    int end = min(w, size - p);
    fill(a.begin(), a.end(), 0.);
    fill(b.begin(), b.end(), 0.);
    for (int i = 2; i < end; i++) {
      if (x[i] || y[i]) coeff[p / 2].push_back({p + i, y[i] / h, -x[i] / h});
      auto z = band.data() + size_t(p) * w + size_t(i) * (w - 1);
      double r = 0, s = 0;
      for (int j = i + 1; j < end; j++) {
        a[j] += y[i] * z[j];
        b[j] -= x[i] * z[j];
        r += y[j] * z[j];
        s += x[j] * z[j];
      }
      a[i] -= r;
      b[i] += s;
    }
    auto out = band.data() + size_t(p) * w;
    double c = -1;
    for (int i = 2; i < end; i++) {
      out[i] = a[i] / h;
      out[w + i - 1] = b[i] / h;
      c -= x[i] * out[i];
    }
    out[1] = c / h;
  }
  auto entry = [&](int p, int q) {
    return p < q ? band[size_t(p) * w + q - p] : -band[size_t(q) * w + p - q];
  };
  auto scale = [&](double x, int i, int j) {
    return (1 + u * u) * x / (i % 2 ? u : 1) / (j % 2 ? u : 1);
  };
  double sum = 0, var = 0;
  vector<Block> ad(cells);
  for (int f = 0; f < cells; f++) {
    int p = faces[f];
    Block block;
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < 4; j++)
        block[4 * i + j] = scale(entry(p + i, p + j), i, j);
    block[1] -= 1 / u;
    block[11] -= 1 / u;
    block[4] = -block[1];
    block[14] = -block[11];
    double m = -pf(block);
    sum += m;
    var += 1 - m * m;
    ad[f] = adj(block);
  }

  // Stream distant inverse columns in panels, retaining only w rows.
  constexpr int count = 32;
  using Panel = array<double, 4 * count>;
  vector<Panel> window(w);
  for (int g = 0; g < cells; g += count) {
    int end = min(g + count, cells);
    int f = end - 1;
    for (int p = faces[f] + 2; p >= 0; p -= 2) {
      auto& x = window[p % w];
      auto& y = window[(p + 1) % w];
      x.fill(0.);
      y.fill(0.);
      if (faces[end - 1] + 3 >= p + w) {
        for (auto z : coeff[p / 2]) {
          const auto& v = window[z.index % w];
          for (int j = 0; j < 4 * count; j++) {
            x[j] += z.a * v[j];
            y[j] += z.b * v[j];
          }
        }
      }
      // For nearby columns the recurrence omits the inverse-pivot
      // contribution. Seed those entries from the inverse band instead.
      for (int k = g; k < end && faces[k] < p + w; k++) {
        for (int i = 0; i < 4; i++) {
          int q = faces[k] + i;
          if (q >= p && q < p + w) {
            x[4 * (k - g) + i] = entry(p, q);
            y[4 * (k - g) + i] = entry(p + 1, q);
          }
        }
      }
      if (f < 0 || p != faces[f]) continue;
      for (int k = max(g, f + 1); k < end; k++) {
        Block block;
        for (int i = 0; i < 4; i++)
          for (int j = 0; j < 4; j++)
            block[4 * i + j] =
                scale(window[(p + i) % w][4 * (k - g) + j], i, j);
        var += 2 * cov(ad[f], ad[k], block);
      }
      --f;
    }
  }
  if (!(var > 0 && abs(sum) < cells)) throw runtime_error("moment failure");
  return {base, l * sum, l * l * var, cells * l};
}
// Rotate the short strip to advance one column at a time. Its d spins
// have a free seam (0), periodic seam (+1), or spin-flipped seam (-1).
struct Strip {
  int states;
  Vec column, cross;
  vector<int> squares;
  Strip(int d, int seam, double t, double r)
      : states(1 << (d - 1)),
        column(states),
        cross(states * states),
        squares(cross.size()) {
    int mask = (1 << d) - 1, bonds = d - (seam == 0);
    auto spin = [&](int x, int i) { return (x >> i) & 1 ? -1 : 1; };
    for (int x = 0; x < states; x++) {
      double z = 1. / states;
      for (int i = 0; i < bonds; i++)
        z *=
            1 + t * spin(x, i) * spin(x, (i + 1) % d) * (i == d - 1 ? seam : 1);
      column[x] = z;
      for (int y = 0; y < states; y++) {
        auto pair_weight = [&](int y) {
          double a = 1;
          for (int i = 0; i < d; i++) a *= 1 + t * spin(x, i) * spin(y, i);
          for (int i = 0; i < bonds; i++) {
            int j = (i + 1) % d;
            double v = i == d - 1 ? r * seam : r;
            a *= (1 + v * spin(x, i) * spin(y, j)) *
                 (1 + v * spin(x, j) * spin(y, i));
          }
          return a;
        };
        int k = states * x + y;
        cross[k] = .5 * z * (pair_weight(y) + pair_weight(mask ^ y));
        for (int i = 0; i < bonds; i++)
          squares[k] += spin(x ^ y, i) * spin(x ^ y, (i + 1) % d);
      }
    }
  }
  double logz(int n, double g) const {
    Vec values(cross.size()), p = column, q(states);
    for (size_t i = 0; i < cross.size(); i++)
      values[i] = cross[i] * exp(g * squares[i]);
    double result = 0;
    for (int j = 1; j < n; j++) {
      double total = 0;
      for (int x = 0; x < states; x++) {
        double a = 0;
        for (int y = 0; y < states; y++) a += p[y] * values[states * x + y];
        q[x] = a;
        total += a;
      }
      for (int x = 0; x < states; x++) p[x] = q[x] / total;
      result += log(total);
    }
    return result;
  }
};

struct Interval {
  double lo, hi;
};
// Gaussian mean and variance alone, by quadratic Hermite interpolation.
Interval support(const Gaussian& f) {
  double a = f.M + f.mu, b = f.M - f.mu, v = f.var;
  return {log((v * exp(-a - v / a) + a * a) / (v + a * a)) + v / a,
          log((v + b * b * exp(-v / b - b)) / (v + b * b)) + b};
}

// Tail majorization at any positive cutoff. Grid search affects tightness
// only. Both input bounds are logarithms of centered exponential moments.
void refine(Interval& bounds, const Gaussian& f, double c, double up,
            double down) {
  if (!isfinite(up + down)) throw runtime_error("invalid cylinder bound");
  for (int k = 1; k <= 300; k++) {
    double x = (f.M - f.mu) * k / 300, y = (f.M + f.mu) * k / 300;
    auto penalty = [](double z, double d, double logu) {
      double q = exp(-1.) / d;
      if (logu - d * z > 600) return HUGE_VAL;
      return exp(logu - d * z) * (z * z * q + 8 * z * q * q + 27 * q * q * q) /
             6;
    };
    double hi = x > 600
                    ? HUGE_VAL
                    : f.var * (expm1(x) - x) / (x * x) + penalty(x, c - 1, up);
    double lo = f.var * (expm1(-y) + y) / (y * y) - penalty(y, c, down);
    bounds.hi = min(bounds.hi, log1p(hi));
    if (lo > 0) bounds.lo = max(bounds.lo, log1p(lo));
  }
}

struct Result {
  Gaussian f;
  Interval basic, plain, even, direct;
};
Result solve(int n, double t, double r, int d) {
  auto f = moments(n, t, r);
  if (!f.M) return {f, {}, {}, {}, {f.base, f.base}};
  auto basic = support(f), plain = basic, even = basic;
  Strip open(d - 1, 0, t, r), loop(d, 1, t, r), twist(d, -1, t, r);
  auto upper = [&](double g) {
    double a = open.logz(n, g), b = loop.logz(n, g), c = twist.logz(n, g);
    double tr = max(b, c) + log1p(exp(-abs(b - c))) - log(2.);
    return array<double, 2>{a + (n - d + 1) * b / d, a + (n - d + 1) * tr / d};
  };
  double l = f.M / ((n - 1) * (n - 1));
  for (double c :
       {1.25, 1.5, 2., 3., 4., 6., 9., 12., 18., 24., 36., 48., 72., 96.}) {
    if ((c - 1) * l > .32) continue;
    auto up = upper((c - 1) * l), down = upper(-(c + 1) * l);
    refine(plain, f, c, up[0] - f.base - c * f.mu, down[0] - f.base + c * f.mu);
    refine(even, f, c, up[1] - f.base - c * f.mu, down[1] - f.base + c * f.mu);
  }
  // Lower strip-only control by log convexity at even powers. For an
  // even grid, bound one additional row by Jensen under independent ends.
  double z = open.logz(n, 0), previous = Strip(d - 3, 0, t, r).logz(n, 0);
  double lower = z + (n - d + 1 - (n % 2 == 0)) * (z - previous) / 2;
  if (n % 2 == 0) lower += .5 * n * log1p(-t * t) + (n - 1) * log1p(-r * r);
  Interval direct = {lower, upper(0)[1]};
  return {f, basic, plain, even, direct};
}

double number(const char* s) {
  size_t k;
  double x = stod(s, &k);
  if (string(s).size() != k || !isfinite(x))
    throw runtime_error("invalid number");
  return x;
}
int main(int argc, char** argv) try {
  if (argc != 6) throw runtime_error("usage: cylinder L t r d repeats");
  double n = number(argv[1]), t = number(argv[2]), r = number(argv[3]),
         d = number(argv[4]), count = number(argv[5]);
  if (!(n >= 3 && n <= 49 && n == floor(n) && abs(t) < 1 && abs(r) <= .32 &&
        (r == 0 || abs(r) >= .0001) && d >= 4 && d <= 10 && d <= n + 1 &&
        d == floor(d) && int(d) % 2 == 0 && count >= 1 && count <= 1000 &&
        count == floor(count)))
    throw runtime_error(
        "need L in [3,49], |t|<1, |r| in [0.0001,0.32] or zero, even d in "
        "[4,min(10,L+1)] and 1..1000 repeats");
  cout << setprecision(17);
  for (int i = 0; i < int(count); i++) {
    auto start = chrono::steady_clock::now();
    auto a = solve(int(n), t, r, int(d));
    double elapsed =
        chrono::duration<double>(chrono::steady_clock::now() - start).count();
    double center = a.f.base + a.f.mu;
    if (!(isfinite(a.direct.lo + a.direct.hi) &&
          a.direct.lo <= a.direct.hi + 1e-9))
      throw runtime_error("strip check failed");
    cout << a.f.base << " " << a.f.mu << " " << a.f.var;
    for (auto b : {a.basic, a.plain, a.even}) {
      if (!(isfinite(center + b.lo + b.hi) && b.lo <= b.hi + 1e-9))
        throw runtime_error("interval check failed");
      cout << " " << center + b.lo << " " << center + b.hi;
    }
    cout << " " << a.direct.lo << " " << a.direct.hi << " " << elapsed << endl;
  }
} catch (const exception& e) {
  cerr << e.what() << '\n';
  return 1;
}
