// WP-1741: SRC/material/nD/LadrunoStressFreeStrain.h without OpenSees, on laws whose zeros are known.
// Compiled and run by tests/test_wp1741_search_cpp.py. Prints one line per check and RESULT: PASS or FAIL.
#include <LadrunoStressFreeStrain.h>
#include <algorithm>
#include <cstdio>
#include <limits>
#include <random>
#include <vector>
namespace L = LadrunoStressFreeStrain;
typedef std::mt19937_64 Random;
static double uniform(Random &r, double a, double b) { return a + (b - a)*(r()>>11)*0x1.0p-53; }
static double power(Random &r, double a, double b) { return pow(10.0, uniform(r, a, b)); }
static int failures = 0;
static void check(bool ok, const char *what, long count = 0)
{
  printf("%s %s %ld\n", ok ? "ok  " : "FAIL", what, count);
  failures += !ok;
}

// ---- one strain: a polygon through (x[i], y[i]). Beyond +-`bad` it refuses or gives a NaN
struct Polygon {
  std::vector<double> x, y;
  double E = 3.0e4, bad = 9.0;
  int beyond = 0, how = 0, n = 0;          // how: the tangent. 0 exact, 1 elastic, 2 secant, 3 none
  double at = 0.0, stress = 0.0, factor = 1.0;
  int piece(double z) const
  {
    const int i = int(std::upper_bound(x.begin(), x.end(), z) - x.begin()) - 1;
    return std::max(0, std::min(i, int(x.size()) - 2));
  }
  double value(double z) const { const int i = piece(z); return y[i] + (y[i+1] - y[i])*(z - x[i])/(x[i+1] - x[i]); }
  double slope(double z) const { const int i = piece(z); return (y[i+1] - y[i])/(x[i+1] - x[i]); }
  int ask(double z, double &s)
  {
    n++;
    at = z;
    if (fabs(z) > bad && beyond == 1) { stress = s = 0.0; return -1; }
    stress = s = (fabs(z) > bad) ? std::numeric_limits<double>::quiet_NaN() : value(z);
    return 0;
  }
  double tangent() const
  {
    const double k = slope(at);
    return how == 0 ? k : how == 1 ? E : how == 2 ? (fabs(at) > 1e-14 ? factor*stress/at : E) : 0.0;
  }
  int solve(double &strain, double &left)
  {
    n = 0;
    return L::solve([&](double z, double &s) { return ask(z, s); }, [&] { return tangent(); }, [&] { return E; }, strain, left);
  }
};

static void one(const char *what, std::vector<double> x, std::vector<double> y, int how, double start, double want, double bad = 9.0, int beyond = 0)
{
  Polygon w;
  w.x = x; w.y = y; w.how = how; w.bad = bad; w.beyond = beyond;
  double strain = start, left = 0.0;
  const int result = w.solve(strain, left);
  const bool ok = (want == want) ? result == L::CLOSED && fabs(strain - want) < 1.1e-9 : result == L::LEFT_OPEN;
  printf("     result %d strain %.10g stress %.3g after %d\n", result, strain, left, w.n);
  check(ok, what, w.n);
}

// A crack that opens without end: the stress goes towards zero from one side and never reaches it
static void without_end(const char *what, double refusedFrom)
{
  const double E = 3.0e4;
  double at = 0.0, stress = 0.0, strain = 0.0, left = 0.0;
  const int result = L::solve([&](double z, double &s) { at = z; stress = s = -1.0e-4*E*exp(-25.0*z); return z > refusedFrom ? -1 : 0; },
                              [&] { return -25.0*stress; }, [&] { return E; }, strain, left);
  printf("     result %d strain %.10g stress %.3g\n", result, strain, left);
  check(result == L::LEFT_OPEN && fabs(left) <= 1.0e-9*E && strain <= 1.0 && strain == at && left == stress, what);
}

// A smooth law with zeros at a < b < c: it rises at a and c, and falls at b. Newton steps from near b close there. What is left
// at b is round-off: a little more or less than zero, or zero. The answer is the zero on the side of the last commit
static void falling_zero(const char *what, double a, double b, double c, double start, double want, double home = NAN)
{
  const double k = 3.0e4/((c - a)*(c - a));
  long wrong = 0;
  for (double noise : {1.0e-17, -1.0e-17, 0.0}) {
    double at = 0.0, strain = start, left = 0.0;
    const int result = L::solve([&](double z, double &s) { at = z; s = fabs(z - b) < 1.0e-12 ? noise : k*(z - a)*(z - b)*(z - c); return 0; },
                                [&] { return k*((at - b)*(at - c) + (at - a)*(at - c) + (at - a)*(at - b)); }, [&] { return 3.0e4; }, strain, left, true, home);
    printf("     result %d strain %.10g stress %.3g\n", result, strain, left);
    wrong += !(result == L::CLOSED && fabs(strain - want) < 1.1e-9 && strain == at);
  }
  check(wrong == 0, what, wrong);
}

// A layer with next to no strength: the stress rises to 1.5e-9 and then falls slowly. Part 1 already holds an interval of less
// than 1e-9, the turn asks the law farther on, and its answer is not taken. The law must not stay there
static void step_not_taken()
{
  const double E = 3.0e4, r = 1.0e-3, top = r + 5.0e-14;
  double at = 0.0, stress = 0.0, strain = r - 5.0e-10, left = 0.0;
  const int result = L::solve([&](double z, double &s) { at = z; stress = s = z < top ? E*(z - r) : 1.5e-9 - 2.1e-5*(z - r); return 0; },
                              [&] { return at < top ? 0.9*E : -2.1e-5; }, [&] { return E; }, strain, left, true, 0.0);
  printf("     result %d strain %.10g stress %.3g, and the law stands at %.10g with %.3g\n", result, strain, left, at, stress);
  check(result == L::CLOSED && strain == at && left == stress && fabs(stress) < 1.0e-8,
        "a step that was asked and not taken leaves the law at the answer");
}

static void random_laws(long many)
{
  long state = 0, large = 0, falling = 0, nowhere = 0, outside = 0, worse = 0, tooMany = 0, closed = 0;
  for (long k = 0; k < many; k++) {
    Random r(k);
    Polygon w;
    w.E = 3.0e4*pow(10.0, 3*int(uniform(r, 0, 3)) - 3);
    const double span = power(r, -4, 0.1), size = w.E*power(r, -7, -3);
    std::vector<double> c;
    for (int i = int(uniform(r, 1, 7)); i > 0; i--)
      c.push_back(span*uniform(r, -1, 1));
    std::sort(c.begin(), c.end());
    w.x.push_back(-1.5);
    for (double q : c)
      if (q > w.x.back() + 1.0e-7 && q < 1.4)
        w.x.push_back(q);
    w.x.push_back(1.5);
    for (size_t i = 0; i < w.x.size(); i++)          // no piece is steeper than the elastic law
      w.y.push_back(i == 0 ? -size : w.y[i-1] + std::max(-w.E, std::min(w.E, (size*uniform(r, -1, 1) - w.y[i-1])/(w.x[i] - w.x[i-1])))*(w.x[i] - w.x[i-1]));
    w.how = int(uniform(r, 0, 4));
    w.factor = power(r, -2, 2);
    double strain = 0.0, left = 0.0;
    const double first = fabs(w.value(0.0));
    const int result = w.solve(strain, left);
    state += !(strain == w.at && left == w.stress);              // the strain and the stress of the state the law is in
    outside += !(fabs(strain) <= 1.0);
    tooMany += w.n > 130;
    if (result == L::CLOSED) {
      closed++;
      large += !(fabs(left) <= 1.0e-9*w.E);
      const double rise = w.value(strain + 2.0e-9) - w.value(strain - 2.0e-9);
      falling += rise < 0.0 && fabs(left) > 1.0e-13*w.E;         // it may hit one, but it does not close an interval there
      nowhere += fabs(left) > 1.0e-13*w.E && !((w.value(strain - 1.1e-9) < 0.0) != (w.value(strain + 1.1e-9) < 0.0));
    } else
      worse += !(fabs(left) <= first);
  }
  check(closed > many/2, "random laws: closed", closed);
  check(state == 0, "random laws: the strain and stress returned are those of the state", state);
  check(outside == 0, "random laws: nothing beyond a strain of 1", outside);
  check(tooMany == 0, "random laws: the number of evaluations is bounded", tooMany);
  check(large == 0, "random laws: closed means no stress across", large);
  check(falling == 0, "random laws: no interval is closed where the stress falls", falling);
  check(nowhere == 0, "random laws: closed at a change of sign", nowhere);
  check(worse == 0, "random laws: left open no worse than at the start", worse);
}

// ---- three strains: isotropic damage around a point `to`, with a part that is not symmetric. The only zero is `to`
struct Damage {
  double E, nu, to[3], soft, rest, skew, at[3], s[3], tang[3][3], De[3][3];
  bool exact;
  double limit = 1.0e300;
  int n = 0;
  void set()
  {
    const double lam = E*nu/((1 + nu)*(1 - 2*nu)), mu = E/(2*(1 + nu));
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++)
        De[i][j] = (i == j) ? (i < 2 ? lam + 2*mu : mu) : (i < 2 && j < 2 ? lam : 0.0);
  }
  double keep(double e, double &d) const          // what is left of the stiffness at a distance e, and its derivative
  {
    const double k = 1.0e-4;
    d = 0.0;
    if (e <= k)
      return 1.0;
    const double g = k/e*exp(-(e - k)/soft);
    d = -(1.0 - rest)*g*(1.0/e + 1.0/soft);
    return rest + (1.0 - rest)*g;
  }
  int ask(const double z[3], double out[3])
  {
    n++;
    double v[3], e = 0.0, d;
    for (int i = 0; i < 3; i++) { at[i] = z[i]; v[i] = z[i] - to[i]; e += v[i]*v[i]; }
    e = sqrt(e);
    if (e > limit)
      return -1;
    const double w = keep(e, d);
    double f[3];
    for (int i = 0; i < 3; i++)
      f[i] = De[i][0]*v[0] + De[i][1]*v[1] + De[i][2]*v[2];
    f[0] += skew*E*v[2];
    f[2] -= skew*E*v[0];
    for (int i = 0; i < 3; i++) {
      s[i] = out[i] = w*f[i];
      for (int j = 0; j < 3; j++) {
        double D = De[i][j] + (i == 0 && j == 2 ? skew*E : i == 2 && j == 0 ? -skew*E : 0.0);
        tang[i][j] = w*D + (exact && e > 0.0 ? d*f[i]*v[j]/e : 0.0);
      }
    }
    return 0;
  }
};

static void random_laws3(long many, bool exact, bool refuses, const char *what)
{
  long bad = 0, state = 0, most = 0;
  for (long k = 0; k < many; k++) {
    Random r(1000000 + k);
    Damage w;
    w.E = 3.0e4*pow(10.0, 3*int(uniform(r, 0, 3)) - 3);
    w.nu = uniform(r, 0.0, 0.4); w.soft = power(r, -3.5, -2); w.rest = power(r, -3, -0.5); w.skew = uniform(r, 0.0, 0.2); w.exact = exact;
    const double far = power(r, -5, -2);
    double e = 0.0;
    for (int i = 0; i < 3; i++) { w.to[i] = far*uniform(r, -1, 1); e += w.to[i]*w.to[i]; }
    if (refuses)
      w.limit = 1.05*sqrt(e);
    w.set();
    double strain[3] = {0.0, 0.0, 0.0}, left = 0.0;
    const int result = L::solve3([&](const double z[3], double s[3]) { return w.ask(z, s); },
                                 [&](double D[3][3]) { for (int i = 0; i < 9; i++) D[i/3][i%3] = w.tang[i/3][i%3]; },
                                 [&](double D[3][3]) { for (int i = 0; i < 9; i++) D[i/3][i%3] = w.De[i/3][i%3]; }, 1.0e-2, strain, left);
    double off = 0.0;
    for (int i = 0; i < 3; i++) { off = std::max(off, fabs(strain[i] - w.to[i])); state += result >= 0 && strain[i] != w.at[i]; }
    const bool ok = result == L::CLOSED && off < 2.0e-9;
    if (!ok && bad < 3)
      printf("     law %ld: result %d, off %.2g, left %.2g of %.3g, %d evaluations; soft %.2g rest %.2g skew %.2g, zero at %.3g\n", k, result, off, left, w.E, w.n, w.soft, w.rest, w.skew, sqrt(e));
    bad += !ok;
    most = std::max(most, long(w.n));
  }
  printf("     at most %ld evaluations\n", most);
  check(bad == 0, what, bad);
  check(state == 0, "  and the strains returned are those of the state", state);
}

// A linear law whose tangent is `stiff` times too large: 200 steps with it end half way
static void slow3(const char *what, double stiff)
{
  const double E = 3.0e4, to[3] = {1.0e-3, -4.0e-4, 7.0e-4};
  double strain[3] = {0.0, 0.0, 0.0}, left = 0.0;
  auto part = [&](double D[3][3], double k) { for (int i = 0; i < 9; i++) D[i/3][i%3] = (i%4 == 0) ? k*E : 0.2*k*E; };
  int n = 0;
  const int result = L::solve3([&](const double z[3], double s[3]) {
                                 double D[3][3];
                                 part(D, 1.0/stiff);
                                 for (int i = 0; i < 3; i++)
                                   s[i] = D[i][0]*(z[0] - to[0]) + D[i][1]*(z[1] - to[1]) + D[i][2]*(z[2] - to[2]);
                                 n++;
                                 return 0; },
                               [&](double D[3][3]) { part(D, 1.0); }, [&](double D[3][3]) { part(D, 1.0); }, 1.0e-2, strain, left);
  double off = 0.0;
  for (int i = 0; i < 3; i++)
    off = std::max(off, fabs(strain[i] - to[i]));
  printf("     result %d, off %.2g, %d evaluations\n", result, off, n);
  check(result == L::CLOSED && off < 2.0e-9, what, n);
}

// The crack laws again, but without a rest: far away the stress is zero, and nothing tells that from an answer. The steps
// have to stay short enough to find the crack that closes. 1 in 200 of these laws still ends dead, without the limit 1 in 5
static void dead_far_away(long many, const char *what)
{
  long bad = 0;
  for (long k = 0; k < many; k++) {
    Random r(5000000 + k);
    Damage w;
    w.E = 3.0e4; w.nu = uniform(r, 0.0, 0.4); w.soft = power(r, -2.5, -2.0); w.rest = 0.0; w.skew = 0.0; w.exact = true;
    const double far = w.soft*uniform(r, 0.3, 1.0), a = uniform(r, 0.0, 6.28), b = uniform(r, -1, 1);
    w.to[0] = far*cos(a)*sqrt(1 - b*b); w.to[1] = far*sin(a)*sqrt(1 - b*b); w.to[2] = far*b;
    w.set();
    double strain[3] = {0.0, 0.0, 0.0}, left = 0.0;
    const int result = L::solve3([&](const double z[3], double s[3]) { return w.ask(z, s); },
                                 [&](double D[3][3]) { for (int i = 0; i < 9; i++) D[i/3][i%3] = w.tang[i/3][i%3]; },
                                 [&](double D[3][3]) { for (int i = 0; i < 9; i++) D[i/3][i%3] = w.De[i/3][i%3]; }, 1.0e-2, strain, left);
    double off = 0.0;
    for (int i = 0; i < 3; i++)
      off = std::max(off, fabs(strain[i] - w.to[i]));
    bad += !(result == L::CLOSED && off < 2.0e-9);
  }
  check(bad < many/100, what, bad);
}

// A tangent with one direction that carries nothing does not rise, whatever its axes are. Round-off must not decide
static void rising(long many)
{
  long dead = 0, alive = 0;
  for (long k = 0; k < many; k++) {
    Random r(7000000 + k);
    double q[4], n = 0.0;                            // a random rotation
    for (double &v : q) { v = uniform(r, -1, 1); n += v*v; }
    for (double &v : q) v /= sqrt(n);
    const double w = q[0], x = q[1], y = q[2], z = q[3];
    const double Q[3][3] = {{1 - 2*(y*y + z*z), 2*(x*y - w*z), 2*(x*z + w*y)}, {2*(x*y + w*z), 1 - 2*(x*x + z*z), 2*(y*z - w*x)}, {2*(x*z - w*y), 2*(y*z + w*x), 1 - 2*(x*x + y*y)}};
    for (int kind = 0; kind < 2; kind++) {
      const double E = 3.0e4, value[3] = {E, 0.6*E, kind*1.0e-6*E};
      double D[3][3];
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          D[i][j] = Q[0][i]*value[0]*Q[0][j] + Q[1][i]*value[1]*Q[1][j] + Q[2][i]*value[2]*Q[2][j];
      (kind ? alive : dead) += L::rising3(D, E);
    }
  }
  check(dead == 0, "a tangent with a dead direction does not rise", dead);
  check(alive == many, "one with a millionth of the stiffness there does", alive);
}

// Infinite between a stress below zero and one above it: no answer, and no end of an interval
static void infinite(const char *what)
{
  double strain = 0.0, left = 0.0;
  const int result = L::solve([&](double z, double &s) { s = z < 1.0e-3 ? -1.0 : z < 2.0e-3 ? std::numeric_limits<double>::infinity() : 1.0; return 0; },
                              [&] { return 300.0; }, [&] { return 3.0e4; }, strain, left);
  printf("     result %d strain %.10g stress %.3g\n", result, strain, left);
  check(result == L::LAW_FAILED, what);
}

// Smooth and rising, nearly flat up to the zero and much stiffer than the elastic tangent there. Found after more than 20
// evaluations (a law of the Gemini review)
static void steep(const char *what, double stiff)
{
  const double E = 3.0e4, zero = 0.25000000037;
  double at = 0.0, strain = 0.0, left = 0.0;
  int n = 0;
  auto root = [&](double z) { return sqrt((z - zero)*(z - zero) + 1.0e-22); };
  const int result = L::solve([&](double z, double &s) {
                                n++;
                                at = z;
                                s = E*(-1.5e-8 + 1.0e-8*tanh(1.0e7*z) + 1.0e-9*z + 0.5*stiff*(z - zero + root(z)));
                                return 0;
                              },
                              [&] {
                                const double t = tanh(1.0e7*at);
                                return E*(0.1*(1.0 - t*t) + 1.0e-9 + 0.5*stiff*(1.0 + (at - zero)/root(at)));
                              },
                              [&] { return E; }, strain, left);
  printf("     result %d strain %.12g stress %.3g\n", result, strain, left);
  check(result == L::CLOSED && fabs(strain - zero) < 1.1e-9 && fabs(left) <= 1.0e-9*E && n > 20, what, n);
}

// Without the search: the first seven evaluations, and the best of them
static void no_search()
{
  const double E = 3.0e4;
  int n = 0;
  double at = 0.0, strain = 0.0, left = 0.0, stress = 0.0;
  int result = L::solve([&](double z, double &s) { n++; at = z; stress = s = E*(z - 2.0e-3); return 0; },
                        [&] { return 1.01*E; }, [&] { return E; }, strain, left, false);
  check(result == L::CLOSED && fabs(strain - 2.0e-3) < 1.0e-11 && strain == at && left == stress && n > 2 && n <= 8,
        "without the search: a tangent 1.01 times too stiff closes", n);
  n = 0;
  strain = 0.0;
  result = L::solve([&](double z, double &s) { n++; at = z; stress = s = E*(z - 2.0e-3); return 0; },
                    [&] { return 1.0e3*E; }, [&] { return E; }, strain, left, false);
  check(result == L::LEFT_OPEN && strain > 0.0 && strain == at && left == stress && n <= 8, "  and one 1000 times too stiff is left open", n);
}

// Three strains: no answer, or one that is too far away. The strains returned are those of the state
static void open3(const char *what, double far, double jump)
{
  const double E = 3.0e4, zero[3] = {far, 1.0e-4, -2.0e-4};
  double at[3] = {0.0, 0.0, 0.0}, strain[3] = {0.0, 0.0, 0.0}, left = 0.0;
  int n = 0;
  auto law = [&](const double z[3], double s[3]) {
    n++;
    for (int i = 0; i < 3; i++) { at[i] = z[i]; s[i] = E*(z[i] - zero[i]); }
    s[0] += z[0] < far ? -jump : jump;
    return 0;
  };
  auto D = [&](double d[3][3]) { for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) d[i][j] = i == j ? E : 0.0; };
  const int result = L::solve3(law, D, D, 1.0e-2, strain, left);
  const double size = sqrt(strain[0]*strain[0] + strain[1]*strain[1] + strain[2]*strain[2]);
  printf("     result %d strain %.6g stress %.3g\n", result, size, left);
  check(result == L::LEFT_OPEN && size <= 1.0 && left > 0.0 && strain[0] == at[0] && strain[1] == at[1] && strain[2] == at[2], what, n);
}

// Three strains: the crack that opens without end, of a law that refuses wider ones
static void without_end3(const char *what, double refusedFrom, bool refused)
{
  const double E = 3.0e4;
  double at[3] = {0.0, 0.0, 0.0}, strain[3] = {0.0, 0.0, 0.0}, left = 0.0, s0 = 0.0;
  int n = 0;
  auto law = [&](const double z[3], double s[3]) {
    n++;
    for (int i = 0; i < 3; i++) { at[i] = z[i]; s[i] = E*z[i]; }
    s[0] = s0 = -1.0e-4*E*exp(-25.0*z[0]);
    return z[0] > refusedFrom ? -1 : 0;
  };
  auto D = [&](double d[3][3]) { for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) d[i][j] = i == j ? E : 0.0; d[0][0] = -25.0*s0; };
  auto De = [&](double d[3][3]) { for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) d[i][j] = i == j ? E : 0.0; };
  const int result = L::solve3(law, D, De, 1.0e-2, strain, left);
  printf("     result %d strain %.6g stress %.3g\n", result, strain[0], left);
  check(refused ? result == L::LAW_FAILED : result >= 0 && left <= 1.0e-9*E && strain[0] == at[0], what, n);
}

int main()
{
  const double none = std::numeric_limits<double>::quiet_NaN();
  one("linear", {-1.5, 1.5}, {-4.5e4, 4.5e4}, 0, 1e-3, 0.0);
  one("a dead branch, then a crack that closes", {-1.5, -1e-3, 1.5}, {-4.5e4, 1e-9, 1e-9}, 0, 0.0, -1e-3);
  one("the same, with a tangent that is not quite zero there", {-1.5, -1e-3, 1.5}, {-4.5e4, 1e-9, 1e-9 + 1e-12}, 0, 0.0, -1e-3);
  one("a secant tangent a million times too stiff", {-1.5, 1.5}, {-1.5, 1.4}, 1, 1e-1, 0.05/0.9666666666666667 - 1e-12 + 0.0);
  one("the law refuses a little beyond the zero", {-1.5, 0.04, 1.5}, {-3.0, 0.0, 30.0}, 3, 0.0, 0.04, 0.05, 1);
  one("the law has no number a little beyond the zero", {-1.5, 0.04, 1.5}, {-3.0, 0.0, 30.0}, 3, 0.0, 0.04, 0.05, 2);
  one("a softening tangent throws it out of the interval to where the law refuses", {-1.5, 0.0, 2e-3, 2.2e-3, 1.5}, {-300.0, -20.0, -19.9, 3.0, 2.9}, 0, 0.0, 0.002 + 2e-4*19.9/22.9, 0.5, 1);
  one("no zero within a strain of 1", {-1.5, 1.5}, {1.0, 2.0}, 0, 0.0, none);
  one("a stress that jumps over zero is left open", {-1.5, 1e-4, 1e-4, 1.5}, {-48.003, -3.0, 2.0, 46.997}, 0, 0.0, none);
  falling_zero("a zero at which the stress falls is no answer", -1.0e-3, 1.3e-4, 1.1e-3, 1.0e-4, -1.0e-3);
  falling_zero("  nor from the other side", -1.0e-3, 1.3e-4, 1.1e-3, 1.6e-4, 1.1e-3);
  falling_zero("  nor from farther away", -1.0e-3, 1.3e-4, 1.1e-3, -3.0e-4, -1.0e-3);
  falling_zero("  the last commit is on the other side of it than the start", -1.0e-3, 1.3e-4, 1.1e-3, 1.6e-4, -1.0e-3, -2.0e-3);
  step_not_taken();
  infinite("a law that is infinite where its stress turns round is refused");
  steep("a smooth law 15 times stiffer than the elastic tangent closes", 15.0);
  steep("  and one 500 times stiffer", 500.0);
  no_search();
  open3("three strains, a stress that jumps over zero is left open", 3.0e-3, 1.0);
  open3("three strains, no zero within a strain of 1", 1.5, 0.0);
  without_end3("three strains, a crack that opens without end, and the law refuses wider ones", 0.9, false);
  without_end3("  and the law refuses it while there is stress left", 0.2, true);
  rising(20000);
  without_end("a crack that opens without end is left where next to nothing is left", 9.0);
  without_end("the same, and the law refuses wider cracks", 0.7);
  random_laws(200000);
  random_laws3(20000, false, false, "three strains, secant tangent: always closed at the only zero");
  random_laws3(20000, true, false, "three strains, exact tangent of a law that softens");
  random_laws3(20000, true, true, "three strains, the law refuses a little beyond the zero");
  slow3("three strains, a tangent 300 times too stiff", 300.0);
  dead_far_away(20000, "three strains, no answer far away where the law is dead");
  printf("RESULT: %s\n", failures ? "FAIL" : "PASS");
  return failures != 0;
}
