/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
** ****************************************************************** */

// LADRUNO-HEADER-START
// ==========================================================================
//
//   ▄█          ▄████████ ████████▄     ▄████████ ███    █▄  ███▄▄▄▄    ▄██████▄
//  ███         ███    ███ ███   ▀███   ███    ███ ███    ███ ███▀▀▀██▄ ███    ███
//  ███         ███    ███ ███    ███   ███    ███ ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███  ▄███▄▄▄▄██▀ ███    ███ ███   ███ ███    ███
//  ███       ▀███████████ ███    ███ ▀▀███▀▀▀▀▀   ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███ ▀███████████ ███    ███ ███   ███ ███    ███
//  ███▌    ▄   ███    ███ ███   ▄███   ███    ███ ███    ███ ███   ███ ███    ███
//  █████▄▄██   ███    █▀  ████████▀    ███    ███ ████████▀   ▀█   █▀   ▀██████▀
//  ▀                                   ███    ███
//
//  Ladruno — a research fork of OpenSees
//  Created by:  Nicolas Mora Bowen  ·  Patricio Palacios  ·  José Abell  ·  Guppi
//
// Header auto-stamped by Ladruno_scripts/stamp_headers.py (art: banner_ASCII.txt).
// Do not hand-edit between the markers; edit the script/art and re-run instead.
// ==========================================================================
// LADRUNO-HEADER-END

// Authors: Nicolas Mora Bowen, Guppi (Ladruño)
// Created: 11/2026  (WP-262)
// Moved:   11/2026  (WP-277) from SRC/material/nD/ to SRC/utility/: contact,
//          solidTransformation, ladrunoUP and the uniaxial kernels all use it.
//          SRC/material/nD/LadrunoDual.h is a forwarding stub, so existing
//          #include "LadrunoDual.h" / <LadrunoDual.h> lines keep working.
//
// LadrunoDual — forward-mode automatic differentiation by dual numbers.
//
// A Dual<N> carries a value v and N directional derivatives d[0..N-1]:
//
//     x = v + sum_i d_i eps_i ,   eps_i eps_j = 0
//
// so every arithmetic operation propagates the chain rule exactly (no step
// size, no truncation, no round-off amplification):  f(x) = f(v) + f'(v) d eps.
// Seeding one input per direction (Dual<6>::variable(strain_i, i)) and pushing
// it through a kernel written ONCE as `template <class T>` returns the full
// Jacobian of the kernel's outputs in one pass.
//
// Design (WP-262; research bench gitAPE/dual-numbers-opensees, survey 01 §5):
//   * fixed N, plain array storage, no heap (the Sacado SFad model);
//   * nestable: Dual<N, Dual<M>> gives second derivatives (energy Hessians);
//   * C++17, header-only, OpenSees-free; compiles under MSVC and g++ (the
//     kernel checks build with g++, the binaries with MSVC);
//   * NO implicit conversion to double: a Dual can never silently lose its
//     derivative. Branches read the value explicitly through value(x);
//   * the value part follows EXACTLY the operations of the double code path,
//     so value(f(Dual)) == f(double) bit for bit for the operations below --
//     provided the compiler does not contract a*b+c into an FMA differently in
//     the two instantiations (MSVC without /arch:AVX2 and g++ without
//     -march=... do not; bit-identity harnesses pass -ffp-contract=off).
//
// Math functions are found by argument-dependent lookup: kernel code calls
// unqualified sqrt/exp/... and gets ::sqrt for double, ladruno_dual::sqrt for
// Dual. Kernels must therefore NOT qualify them as std::sqrt.
//
// Known limits (research/05_downsides.md D4-D6):
//   * sqrt at 0, pow(0, a<1), pow(0, 0) and similar: the value is finite but
//     the derivative is not -- infinite, or NaN when the incoming derivative is
//     0 (0 * inf). Kernels keep their existing guards (normFloor).
//   * WP-277 adds the same kind of limit to its new functions: asin/acos at
//     +-1 (infinite slope), atan2 at the origin (0/0), pow(x, y) at x <= 0
//     with a Dual exponent, seeded or not (log x; NaN lanes at x < 0 even
//     where x^y itself is finite). Kernels guard these points themselves,
//     as sqrt_kink and set_value below do for RC and Concrete3D.
//   * fabs/fmax/fmin and every value-based branch return the derivative of the
//     active branch: one-sided at the kink itself.
//   * Iterative solves: converge, then take ONE Newton step in Dual at the
//     converged point (implicit-function theorem) so the derivative does not
//     lag the value by an iterate.

#ifndef LadrunoDual_h
#define LadrunoDual_h

#include <math.h>
#include <type_traits>

namespace ladruno_dual {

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

  // WP-277: compound assignment with a scalar that has no derivative along these N
  // directions: an arithmetic type, or the inner type S of a nested Dual<N, Dual<M>>.
  // Before WP-277 `x op= s` went through Dual(s) and the Dual/Dual loops above, so
  // every lane carried a v*0 term (d*s + v*0, (d - v*0)*inv, d + 0). Here those terms
  // are DROPPED. The value is bit for bit the same. A lane differs only where it
  // was exactly +-0 (the sign of the zero), or where the value, the scalar or the
  // resulting value is inf/NaN (v*0 = NaN used to poison every lane; x /= 0 or an
  // overflowing quotient did the same). The result equals the binary scalar forms
  // x + s, x - s, x * s bit for bit (they never had the term), for a double, float
  // or integer s. x /= s keeps the old lane rounding d*(1/s), which differs from
  // x / s (d/s): finite lanes stay bit-identical to the pre-WP-277 x /= s.
  // The scalar is COPIED first: x *= x.d[0] must not read a lane the loop has just
  // overwritten. An arithmetic scalar is converted to double, as Dual(s) did, so a
  // long double s rounds before the operation (the binary forms do not).
  // Nested: v op= s recurses, so the inner lanes drop their v*0 terms as well.
  template <class B> struct op_scalar
  { typedef typename std::conditional<std::is_arithmetic<B>::value, double, S>::type type; };
  template <class B, typename std::enable_if<std::is_arithmetic<B>::value || std::is_same<B, S>::value, int>::type = 0>
  Dual& operator+=(const B& b) { const typename op_scalar<B>::type s(b); v += s; return *this; }
  template <class B, typename std::enable_if<std::is_arithmetic<B>::value || std::is_same<B, S>::value, int>::type = 0>
  Dual& operator-=(const B& b) { const typename op_scalar<B>::type s(b); v -= s; return *this; }
  template <class B, typename std::enable_if<std::is_arithmetic<B>::value || std::is_same<B, S>::value, int>::type = 0>
  Dual& operator*=(const B& b)
  {
    const typename op_scalar<B>::type s(b);
    for (int i = 0; i < N; i++) d[i] = d[i]*s;
    v *= s;
    return *this;
  }
  template <class B, typename std::enable_if<std::is_arithmetic<B>::value || std::is_same<B, S>::value, int>::type = 0>
  Dual& operator/=(const B& b)
  {
    const typename op_scalar<B>::type s(b);
    const S inv = S(1.0)/s;
    v /= s;
    for (int i = 0; i < N; i++) d[i] = d[i]*inv;
    return *this;
  }
};

// ---------------------------------------------------------------- traits ---
template <class T> struct is_dual : std::false_type {};
template <int N, class S> struct is_dual<Dual<N, S> > : std::true_type {};

#define LADRUNO_DUAL_ARITH(A) typename std::enable_if<std::is_arithmetic<A>::value, int>::type = 0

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
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> operator+(const Dual<N, S>& a, A b) { Dual<N, S> r(a); r.v = a.v + b; return r; }
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> operator+(A a, const Dual<N, S>& b) { Dual<N, S> r(b); r.v = a + b.v; return r; }
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> operator-(const Dual<N, S>& a, A b) { Dual<N, S> r(a); r.v = a.v - b; return r; }
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> operator-(A a, const Dual<N, S>& b)
{
  Dual<N, S> r(uninit_t(), a - b.v);
  for (int i = 0; i < N; i++) r.d[i] = -b.d[i];
  return r;
}
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> operator*(const Dual<N, S>& a, A b)
{
  Dual<N, S> r(uninit_t(), a.v * b);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i] * b;
  return r;
}
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> operator*(A a, const Dual<N, S>& b)
{
  Dual<N, S> r(uninit_t(), a * b.v);
  for (int i = 0; i < N; i++) r.d[i] = a * b.d[i];
  return r;
}
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> operator/(const Dual<N, S>& a, A b)
{
  Dual<N, S> r(uninit_t(), a.v / b);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i] / b;
  return r;
}
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> operator/(A a, const Dual<N, S>& b)
{
  Dual<N, S> r(uninit_t(), a / b.v);                         // d(a/b) = -(a/b) db / b
  const S inv = S(1.0)/b.v;
  for (int i = 0; i < N; i++) r.d[i] = -(r.v*b.d[i])*inv;
  return r;
}

// WP-277: mixed nested Dual<N, Dual<M>> / inner scalar Dual<M>. The arithmetic forms
// above reject a Dual operand (is_arithmetic), and deduction never applies the
// Dual(const S&) converting constructor, so `X + s` with X a Dual<N, Dual<M>> and s a
// Dual<M> did not compile. These mirror the arithmetic forms operation for operation,
// with s carrying its own (inner) lanes. Enabled only when S is itself a Dual, so the
// plain Dual<N> overload set is unchanged.
#define LADRUNO_DUAL_NESTED(S) typename std::enable_if<is_dual<S>::value, int>::type = 0
template <int N, class S, LADRUNO_DUAL_NESTED(S)>
inline Dual<N, S> operator+(const Dual<N, S>& a, const S& b) { Dual<N, S> r(a); r.v = a.v + b; return r; }
template <int N, class S, LADRUNO_DUAL_NESTED(S)>
inline Dual<N, S> operator+(const S& a, const Dual<N, S>& b) { Dual<N, S> r(b); r.v = a + b.v; return r; }
template <int N, class S, LADRUNO_DUAL_NESTED(S)>
inline Dual<N, S> operator-(const Dual<N, S>& a, const S& b) { Dual<N, S> r(a); r.v = a.v - b; return r; }
template <int N, class S, LADRUNO_DUAL_NESTED(S)>
inline Dual<N, S> operator-(const S& a, const Dual<N, S>& b)
{
  Dual<N, S> r(uninit_t(), a - b.v);
  for (int i = 0; i < N; i++) r.d[i] = -b.d[i];
  return r;
}
template <int N, class S, LADRUNO_DUAL_NESTED(S)>
inline Dual<N, S> operator*(const Dual<N, S>& a, const S& b)
{
  Dual<N, S> r(uninit_t(), a.v * b);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i] * b;
  return r;
}
template <int N, class S, LADRUNO_DUAL_NESTED(S)>
inline Dual<N, S> operator*(const S& a, const Dual<N, S>& b)
{
  Dual<N, S> r(uninit_t(), a * b.v);
  for (int i = 0; i < N; i++) r.d[i] = a * b.d[i];
  return r;
}
template <int N, class S, LADRUNO_DUAL_NESTED(S)>
inline Dual<N, S> operator/(const Dual<N, S>& a, const S& b)
{
  Dual<N, S> r(uninit_t(), a.v / b);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i] / b;
  return r;
}
template <int N, class S, LADRUNO_DUAL_NESTED(S)>
inline Dual<N, S> operator/(const S& a, const Dual<N, S>& b)
{
  Dual<N, S> r(uninit_t(), a / b.v);
  const S inv = S(1.0)/b.v;
  for (int i = 0; i < N; i++) r.d[i] = -(r.v*b.d[i])*inv;
  return r;
}

// ------------------------------------------------ comparisons (on value) ---
#define LADRUNO_DUAL_CMP(OP)                                                          \
  template <int N, class S>                                                           \
  inline bool operator OP(const Dual<N, S>& a, const Dual<N, S>& b) { return a.v OP b.v; } \
  template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>                           \
  inline bool operator OP(const Dual<N, S>& a, A b) { return a.v OP b; }              \
  template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>                           \
  inline bool operator OP(A a, const Dual<N, S>& b) { return a OP b.v; }              \
  template <int N, class S, LADRUNO_DUAL_NESTED(S)>   /* WP-277: nested vs inner */   \
  inline bool operator OP(const Dual<N, S>& a, const S& b) { return a.v OP b; }       \
  template <int N, class S, LADRUNO_DUAL_NESTED(S)>                                   \
  inline bool operator OP(const S& a, const Dual<N, S>& b) { return a OP b.v; }
LADRUNO_DUAL_CMP(<)
LADRUNO_DUAL_CMP(>)
LADRUNO_DUAL_CMP(<=)
LADRUNO_DUAL_CMP(>=)
LADRUNO_DUAL_CMP(==)
LADRUNO_DUAL_CMP(!=)
#undef LADRUNO_DUAL_CMP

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
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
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
// WP-277: x^y with a seeded exponent (consolidates LadrunoBondSlipKernel.h powT, whose
// lane formula this is, term for term):  d(x^y) = y x^(y-1) dx + x^y ln(x) dy.
// At x == 0 the y-term x^y ln x is 0*(-inf): for y > 0 it is replaced by its limit 0,
// and y == 0 returns the constant 1 (the convention of pow(x, 0) above; the
// y-derivative there is singular). x < 0, or x == 0 with y < 0, keeps the general
// formula and its NaN / inf lanes (log of a non-positive number): with a Dual
// exponent that holds even when y carries no lanes (r*log(x) = NaN, NaN*0 = NaN).
// Type the exponent double, and call pow(Dual, double), where x may be negative.
template <int N, class S>
inline Dual<N, S> pow(const Dual<N, S>& x, const Dual<N, S>& y)
{
  using ::pow; using ::log;
  if (x.v == 0.0 && y.v >= 0.0) {
    if (y.v == 0.0) return Dual<N, S>(S(1.0));
    Dual<N, S> r(uninit_t(), pow(x.v, y.v));
    const S kx = y.v*pow(x.v, y.v - 1.0);
    for (int i = 0; i < N; i++) r.d[i] = kx*x.d[i];
    return r;
  }
  Dual<N, S> r(uninit_t(), pow(x.v, y.v));
  const S kx = y.v*pow(x.v, y.v - 1.0);
  const S ky = r.v*log(x.v);
  for (int i = 0; i < N; i++) r.d[i] = kx*x.d[i] + ky*y.d[i];
  return r;
}
// WP-277: a^y, constant base:  d(a^y) = a^y ln(a) dy. Same conventions at a == 0.
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> pow(A a, const Dual<N, S>& y)
{
  using ::pow; using ::log;
  if (a == A(0) && y.v >= 0.0) {
    if (y.v == 0.0) return Dual<N, S>(S(1.0));
    Dual<N, S> r(uninit_t(), pow(S(a), y.v));
    for (int i = 0; i < N; i++) r.d[i] = S(0.0);
    return r;
  }
  Dual<N, S> r(uninit_t(), pow(S(a), y.v));
  const S k = r.v*log(S(a));
  for (int i = 0; i < N; i++) r.d[i] = k*y.d[i];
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
// WP-277: the remaining elementary functions. Same pattern: the value is the inner
// type's own function (the plain <math.h> call for double), the lanes the chain rule.
template <int N, class S>
inline Dual<N, S> tan(const Dual<N, S>& a)
{
  using ::tan;
  Dual<N, S> r(uninit_t(), tan(a.v));
  const S k = S(1.0) + r.v*r.v;                  // sec^2 = 1 + tan^2
  for (int i = 0; i < N; i++) r.d[i] = a.d[i]*k;
  return r;
}
// asin / acos: the lane formulas of the test-local copies they replace
// (tests/ladruno_hs_dual_check.cpp, WP-268), term for term. Infinite slope at +-1.
template <int N, class S>
inline Dual<N, S> asin(const Dual<N, S>& a)
{
  using ::asin; using ::sqrt;
  Dual<N, S> r(uninit_t(), asin(a.v));
  const S k = S(1.0) / sqrt(S(1.0) - a.v * a.v);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i] * k;
  return r;
}
template <int N, class S>
inline Dual<N, S> acos(const Dual<N, S>& a)
{
  using ::acos; using ::sqrt;
  Dual<N, S> r(uninit_t(), acos(a.v));
  const S k = -S(1.0) / sqrt(S(1.0) - a.v * a.v);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i] * k;
  return r;
}
template <int N, class S>
inline Dual<N, S> atan(const Dual<N, S>& a)
{
  using ::atan;
  Dual<N, S> r(uninit_t(), atan(a.v));
  const S k = S(1.0) / (S(1.0) + a.v*a.v);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i]*k;
  return r;
}
// atan2(y, x): d = (x dy - y dx) / (x^2 + y^2); 0/0 (NaN lanes) at the origin.
template <int N, class S>
inline Dual<N, S> atan2(const Dual<N, S>& y, const Dual<N, S>& x)
{
  using ::atan2;
  Dual<N, S> r(uninit_t(), atan2(y.v, x.v));
  const S inv = S(1.0) / (x.v*x.v + y.v*y.v);
  for (int i = 0; i < N; i++) r.d[i] = (x.v*y.d[i] - y.v*x.d[i])*inv;
  return r;
}
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> atan2(const Dual<N, S>& y, A x)
{
  using ::atan2;
  Dual<N, S> r(uninit_t(), atan2(y.v, S(x)));
  const S k = S(x) / (S(x)*S(x) + y.v*y.v);
  for (int i = 0; i < N; i++) r.d[i] = y.d[i]*k;
  return r;
}
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> atan2(A y, const Dual<N, S>& x)
{
  using ::atan2;
  Dual<N, S> r(uninit_t(), atan2(S(y), x.v));
  const S k = -S(y) / (x.v*x.v + S(y)*S(y));
  for (int i = 0; i < N; i++) r.d[i] = x.d[i]*k;
  return r;
}
template <int N, class S>
inline Dual<N, S> sinh(const Dual<N, S>& a)
{
  using ::sinh; using ::cosh;
  Dual<N, S> r(uninit_t(), sinh(a.v));
  const S k = cosh(a.v);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i]*k;
  return r;
}
template <int N, class S>
inline Dual<N, S> cosh(const Dual<N, S>& a)
{
  using ::sinh; using ::cosh;
  Dual<N, S> r(uninit_t(), cosh(a.v));
  const S k = sinh(a.v);
  for (int i = 0; i < N; i++) r.d[i] = a.d[i]*k;
  return r;
}
template <int N, class S>
inline Dual<N, S> tanh(const Dual<N, S>& a)
{
  using ::tanh;
  Dual<N, S> r(uninit_t(), tanh(a.v));
  const S k = S(1.0) - r.v*r.v;                  // sech^2 = 1 - tanh^2
  for (int i = 0; i < N; i++) r.d[i] = a.d[i]*k;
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
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> fmax(const Dual<N, S>& a, A b) { return fmax(a, Dual<N, S>(b)); }
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> fmax(A a, const Dual<N, S>& b) { return fmax(Dual<N, S>(a), b); }
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> fmin(const Dual<N, S>& a, A b) { return fmin(a, Dual<N, S>(b)); }
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> fmin(A a, const Dual<N, S>& b) { return fmin(Dual<N, S>(a), b); }
// WP-277: nested Dual<N, Dual<M>> against its inner scalar
template <int N, class S, LADRUNO_DUAL_NESTED(S)>
inline Dual<N, S> fmax(const Dual<N, S>& a, const S& b) { return fmax(a, Dual<N, S>(b)); }
template <int N, class S, LADRUNO_DUAL_NESTED(S)>
inline Dual<N, S> fmax(const S& a, const Dual<N, S>& b) { return fmax(Dual<N, S>(a), b); }
template <int N, class S, LADRUNO_DUAL_NESTED(S)>
inline Dual<N, S> fmin(const Dual<N, S>& a, const S& b) { return fmin(a, Dual<N, S>(b)); }
template <int N, class S, LADRUNO_DUAL_NESTED(S)>
inline Dual<N, S> fmin(const S& a, const Dual<N, S>& b) { return fmin(Dual<N, S>(a), b); }

// WP-277: abs is fabs (std::abs(double) and fabs agree for every double, -0.0 and NaN included).
template <int N, class S>
inline Dual<N, S> abs(const Dual<N, S>& a) { return fabs(a); }

// ------------------------------------------------- kink and clamp helpers ---
// WP-277: sqrt at a cone apex (consolidates LadrunoRCKernel.h sqrtKink, WP-263).
// The value is ::sqrt; at a non-positive argument a Dual gets ZERO lanes (the
// subgradient at the apex) instead of sqrt's 0.5/0 = inf. Positive arguments are
// sqrt() bit for bit. Call it qualified: ladruno_dual::sqrt_kink(x) works for double too.
inline double sqrt_kink(double x) { return ::sqrt(x); }
template <int N, class S>
inline Dual<N, S> sqrt_kink(const Dual<N, S>& x)
{
  if (!(value(x) > 0.0)) return Dual<N, S>(sqrt_kink(x.v));
  return sqrt(x);
}

// set_value(): set the innermost scalar to v and keep every derivative part (the
// generalization of zero_value). For a value clamp that is a round-off guard and not a
// kink: Concrete3D clamps cos 3theta to [-1, 1] for acos while its gradient, which is
// smooth through the meridians, must survive (consolidates LadrunoConcrete3DKernel.h
// clampValueKeepDerivative, WP-264).
inline void set_value(double& x, double v) { x = v; }
template <int N, class S> inline void set_value(Dual<N, S>& x, double v) { set_value(x.v, v); }

#undef LADRUNO_DUAL_NESTED
#undef LADRUNO_DUAL_ARITH

} // namespace ladruno_dual

#endif
