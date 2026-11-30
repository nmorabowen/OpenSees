// WP-277 (LadrunoDual hygiene): the dual-number primitive itself, checked WITHOUT
// building OpenSees. Header-only: SRC/utility/LadrunoDual.h.
//
// Legs, each printing "ok  : ..." or "FAIL: ...":
//
//  P  BIT-IDENTITY OF WHAT EXISTED. `namespace pre277` below is a VERBATIM copy of
//     LadrunoDual.h as it stood before WP-277 (origin/ladruno 5cb4751c5, then at
//     SRC/material/nD/). Only the namespace and the two macro names are renamed.
//     Every operator and function that existed then (the scalar compound forms
//     excepted, leg C) gives the same bytes, value and every lane, at N = 1, 3, 6,
//     12, 30 and nested Dual<2, Dual<3>>, specials included. NaN payloads are
//     compared as NaN (the WP-273 quirk).
//  R  CONSOLIDATION. The new primitives equal verbatim copies of the ad-hoc helpers
//     they replace, value and every lane: BondSlip powT (x != 0), RC sqrtKink,
//     Concrete3D clampValueKeepDerivative, and the HS check's test-local asin/acos.
//  C  SCALAR COMPOUND ASSIGNMENT (decision: the v*0 lane term is dropped).
//     x op= s equals the binary x op s bit for bit for + - * (the binary forms never
//     had the term). The value equals the pre-WP-277 x op= s always. A lane
//     differs from it only where both lanes are a signed zero, or where the value,
//     the scalar or the resulting value is non-finite. The same holds nested, with an arithmetic and with an
//     inner-type scalar.
//  V  VALUE-EXACT. Every new function's value equals <math.h> bit for bit at
//     N = 1, 6, 30 and nested, specials included.
//  D  DERIVATIVES. Every new function's lanes match a central difference.
//  H  NESTING. The Hessian from Dual<2, Dual<2>> matches a central difference of the
//     dual gradient, for a function that uses every new primitive and the mixed
//     nested/inner operators. Those operators equal their promoted forms.
//  K  KINKS AND SPECIALS. pow(0, 0) in all three forms (value 1, lanes exactly 0,
//     nested too), nested x^1 at 0, fabs/abs(-0.0), NaN in fmax/fmin, sqrt_kink at
//     and below 0, set_value, and self-aliasing (x op= x, x op= x.v).
//  B  BREAK-THE-GATE. Each leg's own comparison flags a mutant: a regrouped division
//     (P), a reassociated powT (R), the old v*0 term in x *= s (C), a Dual tan built as
//     sin/cos (V), a wrong atan slope (D), and a tanh whose slope drops its inner lanes
//     (H: the gradient stays right, the Hessian does not).
//
// Build: g++ -O2 -std=c++17 -ffp-contract=off -I SRC/utility (no -march=native),
// see tests/test_ladruno_dual_cpp.py.

#include <math.h>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <cstdarg>
#include <cstdint>
#include <initializer_list>
#include <type_traits>

#include "LadrunoDual.h"

namespace LD = ladruno_dual;

// ============================================================================
//  pre-WP-277 LadrunoDual.h, verbatim (namespace ladruno_dual -> pre277,
//  LADRUNO_DUAL_ARITH -> PRE277_ARITH, LADRUNO_DUAL_CMP -> PRE277_CMP)
// ============================================================================
namespace pre277 {

// WP-273: tag for the operators' result constructor. It sets the value and
// leaves the derivative lanes unwritten; every operator that uses it then
// writes all N lanes before anything reads them. It removes a zero-fill pass
// per operation (N stores the optimizer did not always drop) and changes no
// arithmetic: value and lane formulas are the pre-WP ones, bit for bit.
struct uninit_t {};

template <int N, class S = double>
struct Dual {
  static_assert(N >= 1, "Dual<N> needs at least one derivative direction");

  S v;      // value
  S d[N];   // derivatives along the N seeded directions

  Dual() : v(0.0) { for (int i = 0; i < N; i++) d[i] = S(0.0); }
  Dual(const S& x) : v(x) { for (int i = 0; i < N; i++) d[i] = S(0.0); }
  // WP-273: for LadrunoDual's own operators only. The lanes are left UNWRITTEN: the caller
  // must write all N before anything reads them. Kernel code uses Dual() / Dual(x).
  Dual(uninit_t, const S& x) : v(x) {}
  template <class A, typename std::enable_if<std::is_arithmetic<A>::value, int>::type = 0>
  Dual(A x) : v(S(x)) { for (int i = 0; i < N; i++) d[i] = S(0.0); }

  // an independent variable: value x, unit derivative along direction i
  static Dual variable(const S& x, int i)
  {
    Dual r(x);
    r.d[i] = S(1.0);
    return r;
  }

  Dual& operator+=(const Dual& b) { v += b.v; for (int i = 0; i < N; i++) d[i] += b.d[i]; return *this; }
  Dual& operator-=(const Dual& b) { v -= b.v; for (int i = 0; i < N; i++) d[i] -= b.d[i]; return *this; }
  Dual& operator*=(const Dual& b)
  {
    for (int i = 0; i < N; i++) d[i] = d[i]*b.v + v*b.d[i];
    v *= b.v;
    return *this;
  }
  Dual& operator/=(const Dual& b)
  {
    const S inv = S(1.0)/b.v;
    v = v/b.v;                                     // the value op of the double path
    for (int i = 0; i < N; i++) d[i] = (d[i] - v*b.d[i])*inv;
    return *this;
  }
};

// ---------------------------------------------------------------- traits ---
template <class T> struct is_dual : std::false_type {};
template <int N, class S> struct is_dual<Dual<N, S> > : std::true_type {};

#define PRE277_ARITH(A) typename std::enable_if<std::is_arithmetic<A>::value, int>::type = 0

// value(): the plain double underneath any (possibly nested) Dual; identity on double
inline double value(double x) { return x; }
template <int N, class S> inline double value(const Dual<N, S>& x) { return value(x.v); }

// zero_value(): set the innermost scalar to 0 and keep every derivative part.
// Used for the implicit-function-theorem step at a converged local solve:
//     corr = R/dR;  zero_value(corr);  x -= corr;
// corrects x's derivative to -R_eps/R_x while leaving its value bit-unchanged.
inline void zero_value(double& x) { x = 0.0; }
template <int N, class S> inline void zero_value(Dual<N, S>& x) { zero_value(x.v); }

// ---------------------------------------------------------- arithmetic ----
template <int N, class S> inline Dual<N, S> operator+(const Dual<N, S>& a) { return a; }
template <int N, class S> inline Dual<N, S> operator-(const Dual<N, S>& a)
{
  Dual<N, S> r(uninit_t(), -a.v);
  for (int i = 0; i < N; i++) r.d[i] = -a.d[i];
  return r;
}

template <int N, class S>
inline Dual<N, S> operator+(const Dual<N, S>& a, const Dual<N, S>& b)
{
  Dual<N, S> r(uninit_t(), a.v + b.v);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i] + b.d[i];
  return r;
}
template <int N, class S>
inline Dual<N, S> operator-(const Dual<N, S>& a, const Dual<N, S>& b)
{
  Dual<N, S> r(uninit_t(), a.v - b.v);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i] - b.d[i];
  return r;
}
template <int N, class S>
inline Dual<N, S> operator*(const Dual<N, S>& a, const Dual<N, S>& b)
{
  Dual<N, S> r(uninit_t(), a.v * b.v);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i]*b.v + a.v*b.d[i];
  return r;
}
template <int N, class S>
inline Dual<N, S> operator/(const Dual<N, S>& a, const Dual<N, S>& b)
{
  Dual<N, S> r(uninit_t(), a.v / b.v);
  const S inv = S(1.0)/b.v;
  for (int i = 0; i < N; i++) r.d[i] = (a.d[i] - r.v*b.d[i])*inv;
  return r;
}

// Mixed Dual / arithmetic scalar. Spelled out because template argument
// deduction never applies the double -> Dual converting constructor.
template <int N, class S, class A, PRE277_ARITH(A)>
inline Dual<N, S> operator+(const Dual<N, S>& a, A b) { Dual<N, S> r(a); r.v = a.v + b; return r; }
template <int N, class S, class A, PRE277_ARITH(A)>
inline Dual<N, S> operator+(A a, const Dual<N, S>& b) { Dual<N, S> r(b); r.v = a + b.v; return r; }
template <int N, class S, class A, PRE277_ARITH(A)>
inline Dual<N, S> operator-(const Dual<N, S>& a, A b) { Dual<N, S> r(a); r.v = a.v - b; return r; }
template <int N, class S, class A, PRE277_ARITH(A)>
inline Dual<N, S> operator-(A a, const Dual<N, S>& b)
{
  Dual<N, S> r(uninit_t(), a - b.v);
  for (int i = 0; i < N; i++) r.d[i] = -b.d[i];
  return r;
}
template <int N, class S, class A, PRE277_ARITH(A)>
inline Dual<N, S> operator*(const Dual<N, S>& a, A b)
{
  Dual<N, S> r(uninit_t(), a.v * b);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i] * b;
  return r;
}
template <int N, class S, class A, PRE277_ARITH(A)>
inline Dual<N, S> operator*(A a, const Dual<N, S>& b)
{
  Dual<N, S> r(uninit_t(), a * b.v);
  for (int i = 0; i < N; i++) r.d[i] = a * b.d[i];
  return r;
}
template <int N, class S, class A, PRE277_ARITH(A)>
inline Dual<N, S> operator/(const Dual<N, S>& a, A b)
{
  Dual<N, S> r(uninit_t(), a.v / b);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i] / b;
  return r;
}
template <int N, class S, class A, PRE277_ARITH(A)>
inline Dual<N, S> operator/(A a, const Dual<N, S>& b)
{
  Dual<N, S> r(uninit_t(), a / b.v);                         // d(a/b) = -(a/b) db / b
  const S inv = S(1.0)/b.v;
  for (int i = 0; i < N; i++) r.d[i] = -(r.v*b.d[i])*inv;
  return r;
}

// ------------------------------------------------ comparisons (on value) ---
#define PRE277_CMP(OP)                                                          \
  template <int N, class S>                                                           \
  inline bool operator OP(const Dual<N, S>& a, const Dual<N, S>& b) { return a.v OP b.v; } \
  template <int N, class S, class A, PRE277_ARITH(A)>                           \
  inline bool operator OP(const Dual<N, S>& a, A b) { return a.v OP b; }              \
  template <int N, class S, class A, PRE277_ARITH(A)>                           \
  inline bool operator OP(A a, const Dual<N, S>& b) { return a OP b.v; }
PRE277_CMP(<)
PRE277_CMP(>)
PRE277_CMP(<=)
PRE277_CMP(>=)
PRE277_CMP(==)
PRE277_CMP(!=)
#undef PRE277_CMP

// -------------------------------------------------------------- math ------
// Each one: value through the inner type's own function (so nesting works and
// the double value path is the plain <math.h> call), derivative by chain rule.
template <int N, class S>
inline Dual<N, S> sqrt(const Dual<N, S>& a)
{
  using ::sqrt;
  Dual<N, S> r(uninit_t(), sqrt(a.v));
  const S k = S(0.5)/r.v;                        // infinite at a.v == 0 (see header)
  for (int i = 0; i < N; i++) r.d[i] = a.d[i]*k;
  return r;
}
template <int N, class S>
inline Dual<N, S> exp(const Dual<N, S>& a)
{
  using ::exp;
  Dual<N, S> r(uninit_t(), exp(a.v));
  for (int i = 0; i < N; i++) r.d[i] = a.d[i]*r.v;
  return r;
}
template <int N, class S>
inline Dual<N, S> log(const Dual<N, S>& a)
{
  using ::log;
  Dual<N, S> r(uninit_t(), log(a.v));
  const S inv = S(1.0)/a.v;
  for (int i = 0; i < N; i++) r.d[i] = a.d[i]*inv;
  return r;
}
template <int N, class S, class A, PRE277_ARITH(A)>
inline Dual<N, S> pow(const Dual<N, S>& a, A b)
{
  using ::pow;
  // WP-273: x^0 at x == 0 is the constant 1. The general lane factor b*x^(b-1) is
  // 0*pow(0,-1) = 0*inf = NaN there, so every lane came out NaN (and, nested, so did
  // x^1, whose factor evaluates the inner x^0). Value unchanged (pow(0, 0) == 1); every
  // other (x, b) takes the general path, bit for bit as before.
  if (b == A(0) && a.v == 0.0) return Dual<N, S>(S(1.0));
  Dual<N, S> r(uninit_t(), pow(a.v, b));
  const S k = S(b)*pow(a.v, b - 1.0);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i]*k;
  return r;
}
template <int N, class S>
inline Dual<N, S> sin(const Dual<N, S>& a)
{
  using ::sin; using ::cos;
  Dual<N, S> r(uninit_t(), sin(a.v));
  const S c = cos(a.v);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i]*c;
  return r;
}
template <int N, class S>
inline Dual<N, S> cos(const Dual<N, S>& a)
{
  using ::sin; using ::cos;
  Dual<N, S> r(uninit_t(), cos(a.v));
  const S s = -sin(a.v);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i]*s;
  return r;
}
// fabs / fmax / fmin: derivative of the active branch (one-sided at the kink).
// Values match <math.h> exactly: fabs clears the sign of -0.0, and fmax/fmin
// return the non-NaN argument when exactly one is NaN (C99 semantics).
template <int N, class S>
inline Dual<N, S> fabs(const Dual<N, S>& a)
{
  using ::fabs;
  Dual<N, S> r = (a.v < 0.0) ? -a : a;
  r.v = fabs(a.v);
  return r;
}
template <int N, class S>
inline Dual<N, S> fmax(const Dual<N, S>& a, const Dual<N, S>& b)
{
  if (a.v != a.v) return b;                      // a is NaN
  if (b.v != b.v) return a;                      // b is NaN
  return (a.v >= b.v) ? a : b;
}
template <int N, class S>
inline Dual<N, S> fmin(const Dual<N, S>& a, const Dual<N, S>& b)
{
  if (a.v != a.v) return b;
  if (b.v != b.v) return a;
  return (a.v <= b.v) ? a : b;
}
template <int N, class S, class A, PRE277_ARITH(A)>
inline Dual<N, S> fmax(const Dual<N, S>& a, A b) { return fmax(a, Dual<N, S>(b)); }
template <int N, class S, class A, PRE277_ARITH(A)>
inline Dual<N, S> fmax(A a, const Dual<N, S>& b) { return fmax(Dual<N, S>(a), b); }
template <int N, class S, class A, PRE277_ARITH(A)>
inline Dual<N, S> fmin(const Dual<N, S>& a, A b) { return fmin(a, Dual<N, S>(b)); }
template <int N, class S, class A, PRE277_ARITH(A)>
inline Dual<N, S> fmin(A a, const Dual<N, S>& b) { return fmin(Dual<N, S>(a), b); }

#undef PRE277_ARITH

} // namespace pre277

// ============================================================================
//  The consolidated ad-hoc helpers, verbatim from origin/ladruno 5cb4751c5
// ============================================================================
namespace oldhelpers {
// SRC/material/uniaxial/LadrunoBondSlipKernel.h (WP-267)
template <int N>
inline ladruno_dual::Dual<N> powT(const ladruno_dual::Dual<N>& x, const ladruno_dual::Dual<N>& y)
{
  ladruno_dual::Dual<N> r(::pow(x.v, y.v));
  const double kx = y.v * ::pow(x.v, y.v - 1.0);
  const double ky = r.v * ::log(x.v);
  for (int i = 0; i < N; i++) r.d[i] = kx*x.d[i] + ky*y.d[i];
  return r;
}
// SRC/material/nD/LadrunoRCKernel.h (WP-263)
inline double sqrtKink(double x) { return sqrt(x); }
template <int N, class S>
inline ladruno_dual::Dual<N, S> sqrtKink(const ladruno_dual::Dual<N, S>& x)
{
    if (!(ladruno_dual::value(x) > 0.0)) return ladruno_dual::Dual<N, S>(sqrtKink(x.v));
    return sqrt(x);
}
// SRC/material/nD/LadrunoConcrete3DKernel.h (WP-264)
inline void clampValueKeepDerivative(double& x, double v) { x = v; }
template <int N, class S>
inline void clampValueKeepDerivative(ladruno_dual::Dual<N, S>& x, double v) { clampValueKeepDerivative(x.v, v); }
// tests/ladruno_hs_dual_check.cpp (WP-268), test-local
template <int N, class S>
inline ladruno_dual::Dual<N, S> asin(const ladruno_dual::Dual<N, S>& a) {
  using ::asin; using ::sqrt;
  ladruno_dual::Dual<N, S> r(asin(a.v));
  const S k = S(1.0) / sqrt(S(1.0) - a.v * a.v);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i] * k;
  return r;
}
template <int N, class S>
inline ladruno_dual::Dual<N, S> acos(const ladruno_dual::Dual<N, S>& a) {
  using ::acos; using ::sqrt;
  ladruno_dual::Dual<N, S> r(acos(a.v));
  const S k = -S(1.0) / sqrt(S(1.0) - a.v * a.v);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i] * k;
  return r;
}
} // namespace oldhelpers

// ============================================================================
//  harness
// ============================================================================
static int g_checks = 0, g_fail = 0;
static void gate(bool ok, const char* fmt, ...)
{
    g_checks++;
    if (!ok) g_fail++;
    va_list ap; va_start(ap, fmt);
    printf("%s", ok ? "ok  : " : "FAIL: ");
    vprintf(fmt, ap);
    printf("\n");
    va_end(ap);
}
static uint64_t g_rng = 0x9E3779B97F4A7C15ull;
static double urand()        // [0, 1)
{
    g_rng ^= g_rng << 13; g_rng ^= g_rng >> 7; g_rng ^= g_rng << 17;
    return (double)(g_rng >> 11) * (1.0 / 9007199254740992.0);
}
static double srand1() { return 2.0 * urand() - 1.0; }
static double uin(double a, double b) { return a + (b - a) * urand(); }
// a draw that reaches the special cases with probability p
static double specialOr(double p)
{
    if (urand() >= p) return srand1() * pow(10.0, 4.0 * srand1());
    const double sp[] = { 0.0, -0.0, 1e-310, -1e-310, 1e300, -1e300,
                          HUGE_VAL, -HUGE_VAL, NAN, 1.0, -1.0, 0.5 };
    return sp[(int)(urand() * 12) % 12];
}
static bool sameD(double x, double y)
{
    if (x != x && y != y) return true;                 // NaN == NaN (payloads not compared)
    return std::memcmp(&x, &y, sizeof(double)) == 0;
}
template <class A>
static int ndoubles() { return (int)(sizeof(A) / sizeof(double)); }
template <class A>
static double comp(const A& a, int k)
{
    double x; std::memcpy(&x, reinterpret_cast<const char*>(&a) + k * sizeof(double), sizeof(double)); return x;
}
template <class A, class B>
static bool sameBits(const A& a, const B& b)
{
    static_assert(sizeof(A) == sizeof(B) && sizeof(A) % sizeof(double) == 0, "layouts differ");
    for (int k = 0; k < ndoubles<A>(); k++) if (!sameD(comp(a, k), comp(b, k))) return false;
    return true;
}
template <class A, class B>
static void copyBits(A& to, const B& from)
{
    static_assert(sizeof(A) == sizeof(B), "layouts differ");
    std::memcpy((void*)&to, (const void*)&from, sizeof(A));
}
template <class A>
static void fillSpecial(A& a, double p)
{
    for (int k = 0; k < ndoubles<A>(); k++) { double x = specialOr(p); std::memcpy(reinterpret_cast<char*>(&a) + k * sizeof(double), &x, sizeof(double)); }
}
template <class A>
static void fillRange(A& a, double lo, double hi)
{
    for (int k = 0; k < ndoubles<A>(); k++) { double x = uin(lo, hi); std::memcpy(reinterpret_cast<char*>(&a) + k * sizeof(double), &x, sizeof(double)); }
}
static double relErr(double a, double b) { return fabs(a - b) / fmax(1.0, fmax(fabs(a), fabs(b))); }

// ============================================================================
//  Leg P: every pre-existing operator against the verbatim pre-WP-277 copy
// ============================================================================
template <class NewT, class OldT>
static long legPrimitive(int reps, double pSpecial, long& checked)
{
    long bad = 0;
    for (int r = 0; r < reps; r++) {
        NewT xa, ya; OldT xb, yb;
        fillSpecial(xa, pSpecial); fillSpecial(ya, pSpecial);
        copyBits(xb, xa); copyBits(yb, ya);
        const double s = specialOr(pSpecial);
        const double ex = 0.5 + 2.5 * urand();
#define CMP1(EN, EO) { auto n_ = (EN); auto o_ = (EO); checked++; if (!sameBits(n_, o_)) bad++; }
        CMP1(-xa, -xb)
        CMP1(+xa, +xb)
        CMP1(xa + ya, xb + yb)
        CMP1(xa - ya, xb - yb)
        CMP1(xa * ya, xb * yb)
        CMP1(xa / ya, xb / yb)
        CMP1(xa + s, xb + s)
        CMP1(s + xa, s + xb)
        CMP1(xa - s, xb - s)
        CMP1(s - xa, s - xb)
        CMP1(xa * s, xb * s)
        CMP1(s * xa, s * xb)
        CMP1(xa / s, xb / s)
        CMP1(s / xa, s / xb)
        CMP1(xa * 3, xb * 3)
        CMP1(2 - xa, 2 - xb)
        CMP1(LD::sqrt(xa), pre277::sqrt(xb))
        CMP1(LD::exp(xa), pre277::exp(xb))
        CMP1(LD::log(xa), pre277::log(xb))
        CMP1(LD::pow(xa, ex), pre277::pow(xb, ex))
        CMP1(LD::pow(xa, 2), pre277::pow(xb, 2))
        CMP1(LD::pow(xa, 1), pre277::pow(xb, 1))
        CMP1(LD::pow(xa, 0.0), pre277::pow(xb, 0.0))
        CMP1(LD::sin(xa), pre277::sin(xb))
        CMP1(LD::cos(xa), pre277::cos(xb))
        CMP1(LD::fabs(xa), pre277::fabs(xb))
        CMP1(LD::fmax(xa, ya), pre277::fmax(xb, yb))
        CMP1(LD::fmin(xa, ya), pre277::fmin(xb, yb))
        CMP1(LD::fmax(xa, s), pre277::fmax(xb, s))
        CMP1(LD::fmax(s, xa), pre277::fmax(s, xb))
        CMP1(LD::fmin(xa, s), pre277::fmin(xb, s))
        CMP1(LD::fmin(s, xa), pre277::fmin(s, xb))
        { auto n_ = xa; n_ += ya; auto o_ = xb; o_ += yb; checked++; if (!sameBits(n_, o_)) bad++; }
        { auto n_ = xa; n_ -= ya; auto o_ = xb; o_ -= yb; checked++; if (!sameBits(n_, o_)) bad++; }
        { auto n_ = xa; n_ *= ya; auto o_ = xb; o_ *= yb; checked++; if (!sameBits(n_, o_)) bad++; }
        { auto n_ = xa; n_ /= ya; auto o_ = xb; o_ /= yb; checked++; if (!sameBits(n_, o_)) bad++; }
        { auto n_ = xa; LD::zero_value(n_); auto o_ = xb; pre277::zero_value(o_); checked++; if (!sameBits(n_, o_)) bad++; }
        checked++; if (!sameD(LD::value(xa), pre277::value(xb))) bad++;
        CMP1(LD::sqrt(xa * xa + ya * ya) / (1.0 + LD::fabs(xa - ya)),
             pre277::sqrt(xb * xb + yb * yb) / (1.0 + pre277::fabs(xb - yb)))
        checked++;
        if ((xa < ya) != (xb < yb) || (xa <= s) != (xb <= s) || (s > xa) != (s > xb) ||
            (xa == ya) != (xb == yb) || (xa != s) != (xb != s) || (s >= xa) != (s >= xb)) bad++;
#undef CMP1
    }
    return bad;
}
template <int N>
static long legPrimitiveVariable(long& checked)
{
    long bad = 0;
    for (int i = 0; i < N; i++) {
        const double x = srand1() * 7.0;
        checked++; if (!sameBits(LD::Dual<N>::variable(x, i), pre277::Dual<N>::variable(x, i))) bad++;
        checked++; if (!sameBits(LD::Dual<N>(x), pre277::Dual<N>(x))) bad++;
        checked++; if (!sameBits(LD::Dual<N>(3), pre277::Dual<N>(3))) bad++;
        checked++; if (!sameBits(LD::Dual<N>(), pre277::Dual<N>())) bad++;
    }
    return bad;
}
// mutant: a division with its lanes regrouped as a.d/b.v - r.v*b.d/b.v
static double legPrimitiveMutant(int reps)
{
    long n = 0, caught = 0;
    for (int r = 0; r < reps; r++) {
        LD::Dual<6> a, b;
        a.v = srand1() * 10.0; b.v = 0.5 + urand();
        for (int i = 0; i < 6; i++) { a.d[i] = srand1(); b.d[i] = srand1(); }
        pre277::Dual<6> ao, bo; copyBits(ao, a); copyBits(bo, b);
        const pre277::Dual<6> q = ao / bo;
        LD::Dual<6> m(q.v);
        for (int i = 0; i < 6; i++) m.d[i] = a.d[i] / b.v - q.v * b.d[i] / b.v;
        n++; if (!sameBits(m, q)) caught++;
    }
    return (double)caught / (double)n;
}

// ============================================================================
//  Leg R: the consolidated helpers
// ============================================================================
template <int N>
static long legConsolidation(int reps, long& checked, long& powtChecked)
{
    typedef LD::Dual<N> D;
    long bad = 0;
    for (int r = 0; r < reps; r++) {
        D x, y; fillSpecial(x, 0.25); fillSpecial(y, 0.25);
        if (r % 3 == 0) { x.v = uin(0.01, 3.0); y.v = uin(-2.0, 3.0); }     // the BondSlip domain
        if (!(x.v == 0.0)) {                                               // x == 0: the new convention
            powtChecked++; checked++;
            if (!sameBits(LD::pow(x, y), oldhelpers::powT(x, y))) bad++;
        }
        checked++; if (!sameBits(LD::sqrt_kink(x), oldhelpers::sqrtKink(x))) bad++;
        checked++; if (!sameD(LD::sqrt_kink(x.v), oldhelpers::sqrtKink(x.v))) bad++;
        { D a = x, b = x; const double c = specialOr(0.3);
          LD::set_value(a, c); oldhelpers::clampValueKeepDerivative(b, c); checked++; if (!sameBits(a, b)) bad++; }
        { D u = x; if (r % 2 == 0) u.v = uin(-1.0, 1.0);
          checked++; if (!sameBits(LD::asin(u), oldhelpers::asin(u))) bad++;
          checked++; if (!sameBits(LD::acos(u), oldhelpers::acos(u))) bad++; }
    }
    return bad;
}
static long legConsolidationNested(int reps, long& checked)
{
    typedef LD::Dual<2, LD::Dual<3> > O;
    long bad = 0;
    for (int r = 0; r < reps; r++) {
        O x; fillRange(x, -1.5, 1.5);
        if (r % 4 == 0) x.v.v = 0.0;
        checked++; if (!sameBits(LD::sqrt_kink(x), oldhelpers::sqrtKink(x))) bad++;
        O a = x, b = x; LD::set_value(a, 0.25); oldhelpers::clampValueKeepDerivative(b, 0.25);
        checked++; if (!sameBits(a, b)) bad++;
        O u = x; u.v.v = uin(-0.99, 0.99);
        checked++; if (!sameBits(LD::asin(u), oldhelpers::asin(u))) bad++;
        checked++; if (!sameBits(LD::acos(u), oldhelpers::acos(u))) bad++;
    }
    return bad;
}
// mutant: powT with kx regrouped as y x^y / x (the same derivative, other rounding)
static double legConsolidationMutant(int reps)
{
    long n = 0, caught = 0;
    for (int r = 0; r < reps; r++) {
        LD::Dual<4> x, y; fillRange(x, -1.0, 1.0); fillRange(y, -1.0, 1.0);
        x.v = uin(0.05, 3.0); y.v = uin(-2.0, 3.0);
        LD::Dual<4> m(::pow(x.v, y.v));
        const double kx = y.v * ::pow(x.v, y.v) / x.v, ky = m.v * ::log(x.v);
        for (int i = 0; i < 4; i++) m.d[i] = kx*x.d[i] + ky*y.d[i];
        n++; if (!sameBits(m, LD::pow(x, y))) caught++;
    }
    return (double)caught / (double)n;
}

// ============================================================================
//  Leg C: scalar compound assignment
// ============================================================================
struct CStats { long checked = 0, binaryBad = 0, valueBad = 0, laneBad = 0, zeroSign = 0, nonFinite = 0; };

static bool fin(double x) { return x == x && x != HUGE_VAL && x != -HUGE_VAL; }

// new x op= s vs (a) the binary form x op s (+ - * only) and (b) the pre-WP-277 x op= s.
// Lanes: equal unless both are zeros (sign), or a value / the scalar is non-finite.
template <class NewT, class OldT, class Sc, class OldSc>
static void compoundCase(CStats& st, const NewT& x, const Sc& s, const OldSc& so, int op)
{
    NewT n = x; OldT o; copyBits(o, x);
    NewT b = x;
    switch (op) {
        case 0: n += s; o += so; b = x + s; break;
        case 1: n -= s; o -= so; b = x - s; break;
        case 2: n *= s; o *= so; b = x * s; break;
        default: n /= s; o /= so; break;
    }
    st.checked++;
    if (op < 3 && !sameBits(n, b)) st.binaryBad++;
    if (!sameD(LD::value(n), pre277::value(o))) st.valueBad++;
    // the exemption reads the VALUE parts only (x.v, the result's v, the scalar): a non-finite
    // lane elsewhere does not excuse a difference in another lane
    bool allFinite = true;
    const int nv = (int)(sizeof(x.v) / sizeof(double));
    for (int k = 0; k < nv; k++) if (!fin(comp(x, k)) || !fin(comp(n, k))) allFinite = false;
    for (int k = 0; k < ndoubles<Sc>(); k++) if (!fin(comp(s, k))) allFinite = false;
    for (int k = 0; k < ndoubles<NewT>(); k++) {
        const double a = comp(n, k), c = comp(o, k);
        if (sameD(a, c)) continue;
        if (!allFinite) { st.nonFinite++; continue; }
        if (a == 0.0 && c == 0.0) { st.zeroSign++; continue; }
        st.laneBad++;
    }
}
template <int N>
static void legCompound(CStats& st, int reps, double p)
{
    for (int r = 0; r < reps; r++) {
        LD::Dual<N> x; fillSpecial(x, p);
        const double s = specialOr(p);
        for (int op = 0; op < 4; op++) {
            compoundCase<LD::Dual<N>, pre277::Dual<N> >(st, x, s, s, op);
            const int si = (int)(srand1() * 9.0);
            if (si != 0 || op < 3) compoundCase<LD::Dual<N>, pre277::Dual<N> >(st, x, si, si, op);
            const float sf = (float)specialOr(p);
            compoundCase<LD::Dual<N>, pre277::Dual<N> >(st, x, sf, sf, op);
        }
    }
}
static void legCompoundNested(CStats& st, int reps)
{
    typedef LD::Dual<3> I; typedef pre277::Dual<3> IO;
    typedef LD::Dual<2, I> O; typedef pre277::Dual<2, IO> OO;
    for (int r = 0; r < reps; r++) {
        O x; fillRange(x, -3.0, 3.0);
        for (int k = 0; k < ndoubles<O>(); k++)                // signed-zero parts, so the inner v*0 drop shows
            if (k > 0 && urand() < 0.25) { const double z = (urand() < 0.5) ? 0.0 : -0.0; std::memcpy(reinterpret_cast<char*>(&x) + k * sizeof(double), &z, sizeof(double)); }
        const double s = uin(0.5, 2.0) * (urand() < 0.5 ? -1.0 : 1.0);
        I si; fillRange(si, -2.0, 2.0); si.v = uin(0.5, 2.0);
        IO sio; copyBits(sio, si);
        for (int op = 0; op < 4; op++) {
            compoundCase<O, OO>(st, x, s, s, op);
            compoundCase<O, OO>(st, x, si, OO(sio), op);   // old: through the converting constructor
        }
    }
}
// mutant: gate C's first comparison (x op= s against LadrunoDual's binary x op s), run with
// the pre-WP-277 x *= s (v*0 kept) in place of the new one, on draws with a non-finite value
// or a signed-zero lane: it must flag them
static long legCompoundMutant(int reps)
{
    long caught = 0;
    for (int r = 0; r < reps; r++) {
        LD::Dual<4> x; fillRange(x, -1.0, 1.0);
        if (r % 2) x.v = (r % 4 == 1) ? HUGE_VAL : NAN; else { x.v = 0.1 + fabs(x.v); x.d[1] = -0.0; }  // v > 0: v*0 = +0 flips -0
        const double s = uin(0.5, 2.0);
        pre277::Dual<4> o; copyBits(o, x); o *= s;           // the mutant op=
        if (!sameBits(o, x * s)) caught++;
    }
    return caught;
}

// ============================================================================
//  Leg V: values of the new functions equal <math.h>
// ============================================================================
template <class D>
static long legValues(int reps, double p, long& checked)
{
    long bad = 0;
#define VCHK(EXPR, REF) { checked++; if (!sameD(LD::value(EXPR), (REF))) bad++; }
    for (int r = 0; r < reps; r++) {
        D x, y; fillSpecial(x, p); fillSpecial(y, p);
        if (r % 3 == 0) { LD::set_value(x, uin(-1.2, 1.2)); LD::set_value(y, uin(-3.0, 3.0)); }
        const double xv = LD::value(x), yv = LD::value(y), a = specialOr(p);
        VCHK(LD::tan(x), ::tan(xv))
        VCHK(LD::asin(x), ::asin(xv))
        VCHK(LD::acos(x), ::acos(xv))
        VCHK(LD::atan(x), ::atan(xv))
        VCHK(LD::atan2(y, x), ::atan2(yv, xv))
        VCHK(LD::atan2(y, a), ::atan2(yv, a))
        VCHK(LD::atan2(a, x), ::atan2(a, xv))
        VCHK(LD::sinh(x), ::sinh(xv))
        VCHK(LD::cosh(x), ::cosh(xv))
        VCHK(LD::tanh(x), ::tanh(xv))
        VCHK(LD::abs(x), ::fabs(xv))
        VCHK(LD::abs(x), std::abs(xv))
        VCHK(LD::pow(x, y), ::pow(xv, yv))
        VCHK(LD::pow(a, y), ::pow(a, yv))
        VCHK(LD::pow(2, y), ::pow(2.0, yv))
        VCHK(LD::sqrt_kink(x), ::sqrt(xv))
    }
#undef VCHK
    return bad;
}
// mutant: gate V's comparison run on a Dual tan built as LD::sin/LD::cos (the same value
// in exact arithmetic): it must differ from ::tan on some draws
static long legValuesMutant(int reps)
{
    long caught = 0;
    for (int r = 0; r < reps; r++) {
        const LD::Dual<2> x = LD::Dual<2>::variable(uin(-1.5, 1.5), 0);
        if (!sameD(LD::value(LD::sin(x) / LD::cos(x)), ::tan(LD::value(x)))) caught++;
    }
    return caught;
}

// ============================================================================
//  Leg D: derivatives against a central difference
// ============================================================================
typedef LD::Dual<1> D1;
typedef LD::Dual<2> D2;
template <class F>
static double fdErr1(F f, double lo, double hi, int reps)
{
    double worst = 0.0;
    for (int r = 0; r < reps; r++) {
        const double x = uin(lo, hi), h = 1e-6 * fmax(1.0, fabs(x));
        const double fd = (LD::value(f(D1(x + h))) - LD::value(f(D1(x - h)))) / (2.0 * h);
        const double ad = f(D1::variable(x, 0)).d[0];
        worst = fmax(worst, relErr(ad, fd));
    }
    return worst;
}
template <class F>
static double fdErr2(F f, double xlo, double xhi, double ylo, double yhi, int reps)
{
    double worst = 0.0;
    for (int r = 0; r < reps; r++) {
        const double x = uin(xlo, xhi), y = uin(ylo, yhi);
        const double hx = 1e-6 * fmax(1.0, fabs(x)), hy = 1e-6 * fmax(1.0, fabs(y));
        const D2 g = f(D2::variable(x, 0), D2::variable(y, 1));
        const double fx = (LD::value(f(D2(x + hx), D2(y))) - LD::value(f(D2(x - hx), D2(y)))) / (2.0 * hx);
        const double fy = (LD::value(f(D2(x), D2(y + hy))) - LD::value(f(D2(x), D2(y - hy)))) / (2.0 * hy);
        worst = fmax(worst, fmax(relErr(g.d[0], fx), relErr(g.d[1], fy)));
    }
    return worst;
}

// ============================================================================
//  Leg H: Hessians by nesting
// ============================================================================
// f uses every new primitive and, through c, the mixed operators: c is a double for
// the gradient pass and an inner Dual<2> (zero lanes) for the Hessian pass.
// mutant for the H leg: tanh with its slope taken through value(), the classic nesting bug.
// First derivatives are unchanged (bit for bit at T = Dual<2>); the slope's own inner lanes
// are lost, so only the Hessian is wrong.
template <class T>
static T tanhFlat(const T& a)
{
    T r = LD::tanh(a);
    const double k = 1.0 - LD::value(r) * LD::value(r);
    for (int i = 0; i < (int)(sizeof(a.d) / sizeof(a.d[0])); i++) r.d[i] = a.d[i] * k;
    return r;
}
template <bool MUT, class T, class C>
static T fH(const T& x, const T& y, const C& c)
{
    using namespace ladruno_dual;
    T r = pow(x, y) * sin(x) + atan2(y, x) + (MUT ? tanhFlat(x * y) : tanh(x * y)) + asin(x / 3.0) + cosh(y) / (1.0 + x * x)
        + sinh(x) * tan(y / 2.0) + acos(y / 4.0) + atan(x - y) + abs(x - 3.0) + sqrt_kink(x * x + y)
        + pow(1.7, x * y) + atan2(y, 2.5) + atan2(0.5, x);
    r += x * c + c / y - (y - c) * (c + x) + c * x * y / c;
    r *= 1.5; r -= c; r /= 2.0;
    if (x < c) r += fmax(x, c) * fmin(c, y);
    return r;
}
typedef LD::Dual<2, D2> H2;
template <bool MUT>
static void hessian(double x, double y, double Hm[2][2], double gH[2], double gG[2])
{
    H2 X, Y;
    X.v = D2::variable(x, 0); X.d[0] = D2(1.0); X.d[1] = D2(0.0);
    Y.v = D2::variable(y, 1); Y.d[0] = D2(0.0); Y.d[1] = D2(1.0);
    const H2 F = fH<MUT>(X, Y, D2(2.5));
    for (int j = 0; j < 2; j++) { gH[j] = F.d[j].v; for (int i = 0; i < 2; i++) Hm[j][i] = F.d[j].d[i]; }
    gG[0] = F.v.d[0]; gG[1] = F.v.d[1];
}
template <bool MUT>
static void gradient(double x, double y, double g[2])
{
    const D2 F = fH<MUT>(D2::variable(x, 0), D2::variable(y, 1), 2.5);
    g[0] = F.d[0]; g[1] = F.d[1];
}

// the H gate's measurement: worst relative difference between the nested Hessian and a
// central difference of the dual gradient, over random (x, y)
template <bool MUT>
static void hessianGate(int reps, double& worstH, double& worstSym, double& worstG)
{
    worstH = worstSym = worstG = 0.0;
    for (int r = 0; r < reps; r++) {
        const double x = uin(0.3, 2.0), y = uin(0.3, 2.0);
        double Hm[2][2], gH[2], gG[2], g0[2];
        hessian<MUT>(x, y, Hm, gH, gG);
        gradient<MUT>(x, y, g0);
        for (int j = 0; j < 2; j++) {
            worstG = fmax(worstG, fmax(relErr(gH[j], g0[j]), relErr(gG[j], g0[j])));
            const double h = 1e-5 * fmax(1.0, fabs(j == 0 ? x : y));
            double gp[2], gm[2];
            gradient<MUT>(x + (j == 0 ? h : 0.0), y + (j == 1 ? h : 0.0), gp);
            gradient<MUT>(x - (j == 0 ? h : 0.0), y - (j == 1 ? h : 0.0), gm);
            for (int i = 0; i < 2; i++) worstH = fmax(worstH, relErr(Hm[j][i], (gp[i] - gm[i]) / (2.0 * h)));
        }
        worstSym = fmax(worstSym, relErr(Hm[0][1], Hm[1][0]));
    }
}

// ============================================================================
int main()
{
    printf("WP-277 LadrunoDual check (SRC/utility/LadrunoDual.h)\n");

    // ---------------- P ----------------
    {
        long checked = 0, bad = 0;
        bad += legPrimitive<LD::Dual<1>, pre277::Dual<1> >(4000, 0.25, checked);
        bad += legPrimitive<LD::Dual<3>, pre277::Dual<3> >(4000, 0.25, checked);
        bad += legPrimitive<LD::Dual<6>, pre277::Dual<6> >(4000, 0.25, checked);
        bad += legPrimitive<LD::Dual<12>, pre277::Dual<12> >(2000, 0.25, checked);
        bad += legPrimitive<LD::Dual<30>, pre277::Dual<30> >(1000, 0.25, checked);
        bad += legPrimitive<LD::Dual<2, LD::Dual<3> >, pre277::Dual<2, pre277::Dual<3> > >(3000, 0.05, checked);
        bad += legPrimitive<LD::Dual<2, LD::Dual<3> >, pre277::Dual<2, pre277::Dual<3> > >(1000, 0.0, checked);
        bad += legPrimitiveVariable<1>(checked) + legPrimitiveVariable<6>(checked) + legPrimitiveVariable<30>(checked);
        gate(bad == 0, "P pre-existing LadrunoDual operators equal the pre-WP-277 copy bit for bit, value and every lane (%ld results, %ld differ; N = 1..30, nested, specials)", checked, bad);
        const double caught = legPrimitiveMutant(2000);
        gate(caught > 0.5, "P break-the-gate: a regrouped division is flagged on %.0f%% of draws", 100.0 * caught);
    }

    // ---------------- R ----------------
    {
        long checked = 0, powt = 0, bad = 0;
        bad += legConsolidation<1>(3000, checked, powt);
        bad += legConsolidation<4>(3000, checked, powt);
        bad += legConsolidation<12>(1000, checked, powt);
        bad += legConsolidationNested(2000, checked);
        gate(bad == 0 && powt > 3000, "R pow(Dual, Dual) = BondSlip powT, sqrt_kink = RC sqrtKink, set_value = Concrete3D clampValueKeepDerivative, asin/acos = the HS test-local copies, bit for bit (%ld results, %ld powT, %ld differ)", checked, powt, bad);
        const double caught = legConsolidationMutant(2000);
        gate(caught > 0.3, "R break-the-gate: powT with x^(y-1) regrouped as x^y/x is flagged on %.0f%% of draws", 100.0 * caught);
    }

    // ---------------- C ----------------
    {
        CStats st;
        legCompound<1>(st, 3000, 0.3);
        legCompound<6>(st, 3000, 0.3);
        legCompound<30>(st, 1000, 0.3);
        gate(st.binaryBad == 0, "C x += s, x -= s, x *= s equal x + s, x - s, x * s bit for bit (%ld cases, double/int/float scalars, specials)", st.checked);
        gate(st.valueBad == 0, "C the value of x op= s equals the pre-WP-277 x op= s bit for bit (%ld cases, %ld differ)", st.checked, st.valueBad);
        gate(st.laneBad == 0, "C a lane differs from the pre-WP-277 x op= s only as a signed zero (%ld) or with a non-finite operand (%ld); otherwise %ld", st.zeroSign, st.nonFinite, st.laneBad);
        CStats sn;
        legCompoundNested(sn, 3000);
        gate(sn.binaryBad == 0 && sn.valueBad == 0 && sn.laneBad == 0, "C nested Dual<2, Dual<3>> op= double and op= Dual<3>: binary forms equal, innermost value equal, other parts differ only as signed zeros (%ld cases; %ld signed zeros, %ld/%ld/%ld bad)", sn.checked, sn.zeroSign, sn.binaryBad, sn.valueBad, sn.laneBad);
        const long caught = legCompoundMutant(200);
        gate(caught == 200, "C break-the-gate: with the pre-WP-277 x *= s (v*0 kept), the binary-form comparison flags %ld/200 draws (non-finite value or a -0 lane)", caught);
    }

    // ---------------- V ----------------
    {
        long checked = 0, bad = 0;
        bad += legValues<LD::Dual<1> >(4000, 0.3, checked);
        bad += legValues<LD::Dual<6> >(4000, 0.3, checked);
        bad += legValues<LD::Dual<30> >(1000, 0.3, checked);
        bad += legValues<LD::Dual<2, LD::Dual<3> > >(2000, 0.3, checked);
        gate(bad == 0, "V tan asin acos atan atan2 (3 forms) sinh cosh tanh abs pow (Dual,Dual / A,Dual) sqrt_kink: value equals <math.h> bit for bit (%ld results, %ld differ; specials, nested)", checked, bad);
        const long caught = legValuesMutant(2000);
        gate(caught > 0, "V break-the-gate: a Dual tan built as sin/cos fails the value comparison on %ld/2000 draws", caught);
    }

    // ---------------- D ----------------
    {
        const int R = 2000;
        double e[16]; int k = 0;
        e[k++] = fdErr1([](const D1& x) { return LD::tan(x); }, -1.4, 1.4, R);
        e[k++] = fdErr1([](const D1& x) { return LD::asin(x); }, -0.95, 0.95, R);
        e[k++] = fdErr1([](const D1& x) { return LD::acos(x); }, -0.95, 0.95, R);
        e[k++] = fdErr1([](const D1& x) { return LD::atan(x); }, -6.0, 6.0, R);
        e[k++] = fdErr1([](const D1& x) { return LD::sinh(x); }, -3.0, 3.0, R);
        e[k++] = fdErr1([](const D1& x) { return LD::cosh(x); }, -3.0, 3.0, R);
        e[k++] = fdErr1([](const D1& x) { return LD::tanh(x); }, -3.0, 3.0, R);
        e[k++] = fdErr1([](const D1& x) { return LD::abs(x); }, 0.1, 5.0, R);
        e[k++] = fdErr1([](const D1& x) { return LD::abs(x); }, -5.0, -0.1, R);
        e[k++] = fdErr1([](const D1& x) { return LD::pow(2.5, x); }, -3.0, 3.0, R);
        e[k++] = fdErr1([](const D1& x) { return LD::sqrt_kink(x); }, 0.1, 5.0, R);
        e[k++] = fdErr2([](const D2& x, const D2& y) { return LD::atan2(y, x); }, -3.0, 3.0, 0.2, 3.0, R);
        e[k++] = fdErr2([](const D2& x, const D2& y) { return LD::pow(x, y); }, 0.1, 3.0, -2.0, 3.0, R);
        e[k++] = fdErr2([](const D2& x, const D2& y) { return LD::atan2(y, 1.3) + LD::atan2(-0.7, x); }, -3.0, 3.0, -3.0, 3.0, R);
        double worst = 0.0; for (int i = 0; i < k; i++) worst = fmax(worst, e[i]);
        gate(worst < 1e-6, "D every new function's lanes match a central difference (%d functions/forms, worst rel %.2e)", k, worst);
        const double mut = fdErr1([](const D1& x) { D1 r = LD::atan(x); r.d[0] = x.d[0] / (1.0 + x.v); return r; }, 0.2, 6.0, 200);
        gate(mut > 1e-3, "D break-the-gate: atan with slope 1/(1+x) is flagged (rel %.2e)", mut);
    }

    // ---------------- H ----------------
    {
        double worstH, worstSym, worstG;
        hessianGate<false>(500, worstH, worstSym, worstG);
        gate(worstH < 1e-6 && worstSym < 1e-10 && worstG < 1e-12, "H Dual<2, Dual<2>> Hessian of a function using every new primitive and the mixed nested/inner operators = FD of the dual gradient (worst rel %.2e; symmetry %.2e; both gradient copies %.2e)", worstH, worstSym, worstG);

        // the mixed nested/inner operators against the promoted forms
        typedef LD::Dual<3> I; typedef LD::Dual<2, I> O;
        long checked = 0, bad = 0; double worstDiv = 0.0;
        for (int r = 0; r < 3000; r++) {
            O X; fillRange(X, -3.0, 3.0);
            I s; fillRange(s, -2.0, 2.0); s.v = uin(0.5, 2.0);
            const O Sp(s);
#define PROM(EN, EP) { checked++; if (!sameBits((EN), (EP))) bad++; }
            PROM(X + s, X + Sp) PROM(s + X, Sp + X) PROM(X - s, X - Sp) PROM(s - X, Sp - X)
            PROM(X * s, X * Sp) PROM(s * X, Sp * X)
            PROM(LD::fmax(X, s), LD::fmax(X, Sp)) PROM(LD::fmin(s, X), LD::fmin(Sp, X))
            PROM(LD::fmax(s, X), LD::fmax(Sp, X)) PROM(LD::fmin(X, s), LD::fmin(X, Sp))
#undef PROM
            checked++; if ((X < s) != (X < Sp) || (s >= X) != (Sp >= X) || (X == s) != (X == Sp)) bad++;
            const O q1 = X / s, q2 = X / Sp, q3 = s / X, q4 = Sp / X;
            for (int k = 0; k < ndoubles<O>(); k++) worstDiv = fmax(worstDiv, fmax(relErr(comp(q1, k), comp(q2, k)), relErr(comp(q3, k), comp(q4, k))));
        }
        gate(bad == 0 && worstDiv < 1e-14, "H nested X op s (s the inner Dual<3>) equals X op Dual<2, Dual<3>>(s): + - * fmax fmin and comparisons bit for bit, / to %.1e (%ld results)", worstDiv, checked);

        // break-the-gate: the same gate on f with a flat-slope tanh (gradient right, Hessian wrong)
        double mH, mS, mG;
        hessianGate<true>(100, mH, mS, mG);
        gate(mH > 1e-6 && mG < 1e-12, "H break-the-gate: a tanh whose slope drops its inner lanes keeps the gradient (%.1e) but fails the Hessian gate (rel %.2e)", mG, mH);
    }

    // ---------------- K ----------------
    {
        bool ok = true;
        auto allZero = [](const auto& d) { for (int k = 1; k < ndoubles<std::decay_t<decltype(d)>>(); k++) if (comp(d, k) != 0.0 || std::signbit(comp(d, k))) return false; return true; };
        LD::Dual<3> z = LD::Dual<3>::variable(0.0, 0); z.d[1] = 2.0; z.d[2] = -1.0;
        LD::Dual<3> e = LD::Dual<3>::variable(0.0, 1); e.d[2] = 0.5;
        const LD::Dual<3> p1 = LD::pow(z, 0.0), p2 = LD::pow(z, e), p3 = LD::pow(0.0, e), p4 = LD::pow(-z, e);
        for (const auto* p : { &p1, &p2, &p3, &p4 }) ok = ok && p->v == 1.0 && allZero(*p);
        gate(ok, "K pow(0, 0) = 1 with every lane exactly +0 in all three forms (Dual,double / Dual,Dual / double,Dual), -0.0 base too");

        typedef LD::Dual<2, LD::Dual<3> > O;
        O Z; fillRange(Z, -1.0, 1.0); Z.v.v = 0.0;
        const O q0 = LD::pow(Z, 0.0), q1 = LD::pow(Z, 1.0);
        bool okN = LD::value(q0) == 1.0 && allZero(q0);
        for (int k = 0; k < ndoubles<O>(); k++) okN = okN && fin(comp(q1, k));
        okN = okN && sameD(q1.d[0].v, Z.d[0].v) && sameD(q1.d[1].v, Z.d[1].v);
        gate(okN, "K nested: pow(X, 0) at 0 is the constant 1 and pow(X, 1) at 0 has finite parts with dX as its outer slope (the WP-273 nested case)");

        // y > 0 at x == 0: the y-lane is the limit 0; x-lane y x^(y-1)
        LD::Dual<2> x0 = LD::Dual<2>::variable(0.0, 0), y2 = LD::Dual<2>::variable(2.0, 1), y1 = LD::Dual<2>::variable(1.0, 1);
        const LD::Dual<2> a2 = LD::pow(x0, y2), a1 = LD::pow(x0, y1), a3 = LD::pow(0.0, y2);
        gate(a2.v == 0.0 && a2.d[0] == 0.0 && a2.d[1] == 0.0 && a1.v == 0.0 && a1.d[0] == 1.0 && a1.d[1] == 0.0
             && a3.v == 0.0 && a3.d[1] == 0.0,
             "K pow at x = 0, y > 0: d/dy = 0 (the limit of x^y ln x), d/dx = y x^(y-1) (0 at y = 2, 1 at y = 1)");

        LD::Dual<2> m0(-0.0); m0.d[0] = 3.0; m0.d[1] = -0.0;
        const LD::Dual<2> f0 = LD::fabs(m0), g0 = LD::abs(m0);
        gate(!std::signbit(f0.v) && f0.v == 0.0 && sameBits(f0, g0) && f0.d[0] == 3.0 && std::signbit(f0.d[1]),
             "K fabs(-0.0) and abs(-0.0): value +0.0 (sign cleared, as <math.h>), lanes passed through (the +side)");

        LD::Dual<2> nn(NAN); nn.d[0] = 7.0; nn.d[1] = 8.0;
        LD::Dual<2> b2 = LD::Dual<2>::variable(1.5, 0);
        bool okNaN = sameBits(LD::fmax(nn, b2), b2) && sameBits(LD::fmax(b2, nn), b2) && sameBits(LD::fmin(nn, b2), b2)
                  && sameBits(LD::fmin(b2, nn), b2) && LD::fmax(nn, nn).v != LD::fmax(nn, nn).v
                  && sameBits(LD::fmax(b2, NAN), b2) && sameBits(LD::fmin(NAN, b2), b2)
                  && LD::value(LD::fmax(nn, 2.0)) == 2.0 && LD::fmax(nn, 2.0).d[0] == 0.0;
        gate(okNaN, "K fmax/fmin with one NaN operand return the other operand whole (value and lanes; C99), both NaN -> NaN");

        LD::Dual<3> neg = LD::Dual<3>::variable(-0.5, 0), zer = LD::Dual<3>::variable(0.0, 1), pos = LD::Dual<3>::variable(0.81, 2);
        const LD::Dual<3> k1 = LD::sqrt_kink(neg), k2 = LD::sqrt_kink(zer), k3 = LD::sqrt_kink(pos);
        gate(k1.v != k1.v && allZero(k1) && k2.v == 0.0 && allZero(k2) && sameBits(k3, LD::sqrt(pos)),
             "K sqrt_kink: zero lanes at 0 and below (value ::sqrt, NaN below), sqrt() bit for bit above");

        LD::Dual<3> sv = LD::Dual<3>::variable(1.0000000001, 0); sv.d[1] = -2.0;
        const LD::Dual<3> sv0 = sv; LD::set_value(sv, 1.0);
        gate(sv.v == 1.0 && sv.d[0] == sv0.d[0] && sv.d[1] == sv0.d[1] && sv.d[2] == sv0.d[2], "K set_value clamps the value and keeps every lane");

        // self-aliasing
        bool okA = true;
        for (int r = 0; r < 500; r++) {
            LD::Dual<5> x; fillRange(x, -3.0, 3.0); if (fabs(x.v) < 0.1) x.v = 0.7;
            const LD::Dual<5> c = x;
            LD::Dual<5> a = x; a *= a; okA = okA && sameBits(a, c * c);
            a = x; a /= a; okA = okA && a.v == 1.0; for (int i = 0; i < 5; i++) okA = okA && a.d[i] == 0.0;
            a = x; a += a; okA = okA && sameBits(a, c + c);
            a = x; a -= a; okA = okA && sameBits(a, c - c);
            a = x; a *= a.v; okA = okA && sameBits(a, c * c.v);
            a = x; a /= a.v; { LD::Dual<5> b = c; const double s = c.v; b /= s; okA = okA && sameBits(a, b); }
            a = x; a += a.v; okA = okA && sameBits(a, c + c.v);
            // the scalar aliases a LANE the loop overwrites (review F2): it is copied first
            for (int k = 0; k < 5; k++) {
                const double sk = c.d[k];
                a = x; a *= a.d[k]; okA = okA && sameBits(a, c * sk);
                a = x; a /= a.d[k]; { LD::Dual<5> b = c; b /= sk; okA = okA && sameBits(a, b); }
                a = x; a += a.d[k]; okA = okA && sameBits(a, c + sk);
                a = x; a -= a.d[k]; okA = okA && sameBits(a, c - sk);
            }
            O X; fillRange(X, 0.5, 2.0); const O C = X;
            O A = X; A *= A; okA = okA && sameBits(A, C * C);
            A = X; A /= A; okA = okA && LD::value(A) == 1.0;
            A = X; A *= A.v; okA = okA && sameBits(A, C * C.v);
            { const LD::Dual<3> s0 = C.d[0]; A = X; A *= A.d[0]; okA = okA && sameBits(A, C * s0); }
            { const LD::Dual<3> s1 = C.d[1]; A = X; A /= A.d[1]; O B = C; B /= s1; okA = okA && sameBits(A, B); }
        }
        gate(okA, "K self-aliasing: x *= x, x /= x, x += x, x -= x, x op= x.v and x op= x.d[k] (plain and nested) equal their non-aliased forms (x/x = 1 with zero lanes)");
    }

    printf("[checks] %d gates, %d failed\n", g_checks, g_fail);
    printf("RESULT: %s\n", g_fail == 0 ? "PASS" : "FAIL");
    return g_fail == 0 ? 0 : 1;
}
