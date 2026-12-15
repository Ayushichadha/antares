// Normalized open-boundary zero-field Ising log partition and truncation
// bounds. See README.md for the model, assumptions and derivation.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using Vec = vector<double>;

struct Grid {
  int n;
  Vec horizontal, vertical, slash, backslash;
  Grid(int n, double t = 0, double r = 0, double s = 0)
      : n(n),
        horizontal(n * (n - 1), t),
        vertical(n * (n - 1), t),
        slash((n - 1) * (n - 1), r),
        backslash((n - 1) * (n - 1), s) {}
  void read() {
    for (auto f : {&horizontal, &vertical, &slash, &backslash})
      for (double& value : *f)
        if (!(cin >> value)) throw runtime_error("missing weight");
    string extra;
    if (cin >> extra) throw runtime_error("extra data");
  }
  void validate() const {
    for (auto f : {&horizontal, &vertical, &slash, &backslash})
      for (double value : *f)
        if (!(abs(value) < 1)) throw runtime_error("need |weight| < 1");
  }
};
struct Step {
  int i, j;
  double a, b, l, d, q;
};
struct Answer {
  double log_base, lower, upper;
};
struct Sweep {
  int n, k;
  Vec C, G, tape, px, py;
  vector<Step> ops;
  double base = 0, mean = 0, budget = 0;
  Sweep(int n) : n(n), k(n + 1), C(k * k), G(k * k), px(k), py(k) {
    tape.reserve(size_t(n) * n * 7 * k);
    ops.reserve(3 * n * n);
  }
  // Multiply an adjacent pair factor, or replace the intervening spin
  // using one tilted face. Record only the two or three vectors required
  // by the reverse pass. C and G are skew, with the upper triangle
  // holding pair expectations and their objective derivatives.
  void link(int i, int j, double a, double b = 1, double l = 0) {
    bool cross = j == i + 2;
    int m = i + 1;
    double q = C[i * k + j], d = 1 + a * q, v = a / d;
    if (!(d > 0)) throw runtime_error("bad pivot");
    base += log(d);
    ops.push_back({i, j, a, b, l, d, q});
    size_t pos = tape.size();
    tape.resize(pos + (cross ? 3 : 2) * k);
    double *x = tape.data() + pos, *y = x + k;
    for (int t = 0; t < k; t++) {
      x[t] = C[t * k + i];
      y[t] = C[t * k + j];
    }
    x[i] += 1;
    y[j] -= 1;
    for (int t = 0; t < k; t++) {
      double* row = C.data() + t * k;
      double u1 = v * y[t], u2 = v * x[t];
      for (int s = t + 1; s < k; s++) row[s] += u1 * x[s] - u2 * y[s];
    }
    // Restore skew symmetry. This also enforces the zero diagonal.
    for (int t = 0; t < k; t++) {
      C[t * k + t] = 0;
      for (int s = 0; s < t; s++) C[t * k + s] = -C[s * k + t];
    }
    if (cross) {
      for (int t = 0; t < k; t++) {
        y[k + t] = C[m * k + t];
        C[m * k + t] *= b;
        C[t * k + m] *= b;
      }
    }
  }
  void undo() {
    // Reverse one elementary update, using the Gaussian suffix Hessian.
    auto op = ops.back();
    ops.pop_back();
    auto [i, j, a, b, l, d, q] = op;
    int m = i + 1;
    bool cross = j == i + 2;
    size_t pos = tape.size() - (cross ? 3 : 2) * k;
    double *x = tape.data() + pos, *y = x + k, *z = y + k;
    // Pull G through row scaling and differentiate the inserted middle spin.
    double db = 0, dh = 0, Xe = 0, Ye = 0, Xz = 0, Yz = 0;
    if (cross) {
      for (int t = 0; t < k; t++) {
        db += G[m * k + t] * z[t];
        dh += G[m * k + t] * (y[m] * x[t] - x[m] * y[t]);
        Xe += x[t] * G[t * k + m];
        Ye += y[t] * G[t * k + m];
      }
      for (int t = 0; t < k; t++) {
        G[m * k + t] *= b;
        G[t * k + m] *= b;
      }
    }
    double dot = 0;
    for (int t = 0; t < k; t++) {
      double ax = 0, ay = 0;
      const double* row = G.data() + t * k;
      for (int s = 0; s < k; s++) {
        ax += row[s] * x[s];
        ay += row[s] * y[s];
      }
      px[t] = ax;
      py[t] = ay;
      dot += y[t] * ax;
      if (cross) {
        Xz -= z[t] * ax;
        Yz -= z[t] * ay;
      }
    }
    if (cross) {
      double da = q / d + dot / (d * d);
      // mixed is F_ab / F for the unnormalized, bilinear gate.
      double mixed = da * db + (dh + Yz * Xe - Ye * Xz) / (d * d);
      double moment = -a * b + b * (1 + a * a) * da + a * (1 + b * b) * db -
                      (1 + a * a) * (1 + b * b) * mixed;
      if (!(abs(moment) < 1.00000001)) throw runtime_error("bad moment");
      mean += l * moment;
    }
    double v = a / d;
    for (int t = 0; t < k; t++) {
      if (t != j) {
        G[t * k + j] += v * px[t];
        G[j * k + t] -= v * px[t];
      }
      if (t != i) {
        G[t * k + i] -= v * py[t];
        G[i * k + t] += v * py[t];
      }
    }
    G[i * k + j] += v - v * v * dot;
    G[j * k + i] = -G[i * k + j];
    tape.resize(pos);
  }
  Answer run(const Grid& g) {
    Vec load(n * n), incident(n * n);
    auto nearest = [&](int x, int y, double t) {
      load[x] += abs(t);
      load[y] += abs(t);
    };
    for (int i = 1; i < n; i++) {
      link(i, i + 1, g.horizontal[i - 1]);
      nearest(i - 1, i, g.horizontal[i - 1]);
    }
    for (int row = 1; row < n; row++) {
      int offset = (row - 1) * n;
      link(0, 1, g.vertical[offset]);
      nearest(offset, offset + n, g.vertical[offset]);
      for (int j = 0; j < n - 1; j++) {
        int cell = (row - 1) * (n - 1) + j, p = offset + j;
        double r = g.slash[cell], s = g.backslash[cell], u = abs(r * s);
        // ell = 1/4 log(cosh(2(Jr+Js))/cosh(2(Jr-Js))).
        double l = copysign(
            .25 * log1p(8 * u / (pow(1 - u, 2) + pow(abs(r) - abs(s), 2))),
            r * s);
        double delta = tanh(l), denom = 1 - delta * r * s;
        double a = (r - delta * s) / denom, b = (s - delta * r) / denom;
        budget += abs(l);
        base += log(cosh(l)) + log1p(-delta * r * s);
        link(j, j + 2, a, b, l);
        double h = g.horizontal[row * (n - 1) + j], v = g.vertical[p + 1];
        link(j, j + 1, h);
        link(j + 1, j + 2, v);
        nearest(p + n, p + n + 1, h);
        nearest(p + 1, p + n + 1, v);
        nearest(p + n, p + 1, r);
        nearest(p, p + n + 1, s);
        for (int t : {p, p + 1, p + n, p + n + 1}) {
          load[t] += 3 * abs(delta);
          incident[t] += abs(l);
        }
      }
      // Drop the final old spin, insert a fresh independent left spin.
      for (int i = k - 1; i > 0; i--)
        for (int j = k - 1; j > 0; j--) C[i * k + j] = C[(i - 1) * k + j - 1];
      for (int t = 0; t < k; t++) C[t] = C[t * k] = 0;
    }
    if (budget == 0) return {base, base, base};
    for (int row = n - 1; row > 0; row--) {
      for (int i = 0; i < k - 1; i++)
        for (int j = 0; j < k - 1; j++) G[i * k + j] = G[(i + 1) * k + j + 1];
      for (int t = 0; t < k; t++) G[t * k + n] = G[n * k + t] = 0;
      for (int i = 0; i < 3 * n - 2; i++) undo();
    }
    double w = .5 * (1 + clamp(mean / budget, -1., 1.));
    double upper =
        w == 0 ? -budget : budget + log(w + (1 - w) * exp(-2 * budget));
    double kappa = *max_element(load.begin(), load.end());
    if (kappa < 1) {
      double v = 0;
      for (auto a : incident) v += a * a;
      upper = min(upper, mean + .5 * v / (1 - kappa));
    }
    if (!isfinite(base + mean + upper) || upper < mean - 1e-9)
      throw runtime_error("arithmetic check failed");
    return {base, base + mean, base + max(mean, upper)};
  }
};
double number(const char* token) {
  size_t used;
  double val = stod(token, &used);
  if (used != string(token).size()) throw runtime_error("malformed number");
  return val;
}
int main(int argc, char** argv) try {
  if (argc != 5 && argc != 6)
    throw runtime_error(
        "usage: sweep L t r repeats [s]   or   sweep L grid - repeats  < "
        "weights.txt");
  double size = number(argv[1]), count = number(argv[4]);
  if (!(size >= 2 && size <= 128 && size == floor(size) && count >= 1 &&
        count <= 10000 && count == floor(count)))
    throw runtime_error("invalid L or repeats");
  int n = int(size);
  Grid g(n);
  if (string(argv[2]) == "grid") {
    if (argc != 5 || string(argv[3]) != "-")
      throw runtime_error("expected grid - repeats");
    g.read();
  } else {
    g = Grid(n, number(argv[2]), number(argv[3]),
             number(argv[argc == 6 ? 5 : 3]));
  }
  g.validate();
  cout << setprecision(17);
  for (int i = 0; i < int(count); i++) {
    auto start = chrono::steady_clock::now();
    auto a = Sweep(n).run(g);
    double seconds =
        chrono::duration<double>(chrono::steady_clock::now() - start).count();
    if (!isfinite(a.log_base)) throw runtime_error("arithmetic check failed");
    cout << a.log_base << " " << a.lower << " " << a.upper << " " << seconds
         << '\n';
  }
} catch (const exception& e) {
  cerr << e.what() << '\n';
  return 1;
}
