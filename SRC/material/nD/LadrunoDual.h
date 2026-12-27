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
//   * fabs/fmax/fmin and every value-based branch return the derivative of the
//     active branch: one-sided at the kink itself.
//   * Iterative solves: converge, then take ONE Newton step in Dual at the
//     converged point (implicit-function theorem) so the derivative does not
//     lag the value by an iterate.

#ifndef LadrunoDual_h
#define LadrunoDual_h

#include <math.h>
#include <type_traits>
#if !defined(LADRUNO_DUAL_NO_SIMD) && (defined(__SSE2__) || defined(_M_X64) || defined(_M_AMD64))
#include <emmintrin.h>
#endif

namespace ladruno_dual {

// WP-273: tag for the operators' result constructor. It sets the value and
// leaves the derivative lanes unwritten; every operator that uses it then
// writes all N lanes before anything reads them. It removes a zero-fill pass
// per operation (N stores the optimizer did not always drop) and changes no
// arithmetic: value and lane formulas are the pre-WP ones, bit for bit.
struct uninit_t {};

// Force-inline for the small V6<Dual> helpers of the kernels: MSVC leaves them as
// calls that return 336-byte values (profile, note 09 sec. 9.12). Inlining changes
// no arithmetic.
#if defined(_MSC_VER)
#define LADRUNO_DUAL_FORCEINLINE __forceinline
#elif defined(__GNUC__)
#define LADRUNO_DUAL_FORCEINLINE inline __attribute__((always_inline))
#else
#define LADRUNO_DUAL_FORCEINLINE inline
#endif

// ------------------------------------------------------------- lanes ------
// Ladruno WP-313: the derivative-lane loops, one place. Generic: plain loops. Dual<6, double>
// (the SANISAND tangent) gets SSE2 intrinsics (x64 baseline, no dispatch):
// 3 x __m128d per lane array. Every lane op is the SAME IEEE operation, in the
// same order, as the loop (mul, add, sub, div, sign flip; no FMA, no
// reassociation), so the lanes are bit-identical to the generic path.
// -DLADRUNO_DUAL_NO_SIMD keeps the generic loops (WP-313).
namespace detail {
template <int N, class S> struct Lanes {
  static void add(S* r, const S* a, const S* b) { for (int i = 0; i < N; i++) r[i] = a[i] + b[i]; }
  static void sub(S* r, const S* a, const S* b) { for (int i = 0; i < N; i++) r[i] = a[i] - b[i]; }
  static void neg(S* r, const S* a) { for (int i = 0; i < N; i++) r[i] = -a[i]; }
  static void scale(S* r, const S* a, const S& k) { for (int i = 0; i < N; i++) r[i] = a[i]*k; }
  static void lscale(S* r, const S& k, const S* a) { for (int i = 0; i < N; i++) r[i] = k*a[i]; }
  static void divs(S* r, const S* a, const S& k) { for (int i = 0; i < N; i++) r[i] = a[i]/k; }
  // r = a*bv + av*b
  static void prod(S* r, const S* a, const S& av, const S* b, const S& bv)
  { for (int i = 0; i < N; i++) r[i] = a[i]*bv + av*b[i]; }
  // r = (a - rv*b)*inv
  static void quot(S* r, const S* a, const S& rv, const S* b, const S& inv)
  { for (int i = 0; i < N; i++) r[i] = (a[i] - rv*b[i])*inv; }
  // r = -(rv*b)*inv
  static void rquot(S* r, const S& rv, const S* b, const S& inv)
  { for (int i = 0; i < N; i++) r[i] = -(rv*b[i])*inv; }
  // fused accumulate (addMul): r = r + (the operator's lanes), the same two IEEE steps
  static void addprod(S* r, const S* a, const S& av, const S* b, const S& bv)
  { for (int i = 0; i < N; i++) r[i] = r[i] + (a[i]*bv + av*b[i]); }
  static void addlscale(S* r, const S& k, const S* a) { for (int i = 0; i < N; i++) r[i] = r[i] + k*a[i]; }
  static void addscale(S* r, const S* a, const S& k)  { for (int i = 0; i < N; i++) r[i] = r[i] + a[i]*k; }
};
#if !defined(LADRUNO_DUAL_NO_SIMD) && (defined(__SSE2__) || defined(_M_X64) || defined(_M_AMD64))
template <> struct Lanes<6, double> {
  static __m128d L(const double* p, int i) { return _mm_loadu_pd(p + 2*i); }
  static void St(double* p, int i, __m128d x) { _mm_storeu_pd(p + 2*i, x); }
  static __m128d sgn() { return _mm_set1_pd(-0.0); }
  static void add(double* r, const double* a, const double* b)
  { for (int i = 0; i < 3; i++) St(r, i, _mm_add_pd(L(a, i), L(b, i))); }
  static void sub(double* r, const double* a, const double* b)
  { for (int i = 0; i < 3; i++) St(r, i, _mm_sub_pd(L(a, i), L(b, i))); }
  static void neg(double* r, const double* a)
  { for (int i = 0; i < 3; i++) St(r, i, _mm_xor_pd(L(a, i), sgn())); }
  static void scale(double* r, const double* a, const double& k)
  { const __m128d K = _mm_set1_pd(k); for (int i = 0; i < 3; i++) St(r, i, _mm_mul_pd(L(a, i), K)); }
  static void lscale(double* r, const double& k, const double* a)
  { const __m128d K = _mm_set1_pd(k); for (int i = 0; i < 3; i++) St(r, i, _mm_mul_pd(K, L(a, i))); }
  static void divs(double* r, const double* a, const double& k)
  { const __m128d K = _mm_set1_pd(k); for (int i = 0; i < 3; i++) St(r, i, _mm_div_pd(L(a, i), K)); }
  static void prod(double* r, const double* a, const double& av, const double* b, const double& bv)
  {
    const __m128d A = _mm_set1_pd(av), B = _mm_set1_pd(bv);
    for (int i = 0; i < 3; i++) St(r, i, _mm_add_pd(_mm_mul_pd(L(a, i), B), _mm_mul_pd(A, L(b, i))));
  }
  static void quot(double* r, const double* a, const double& rv, const double* b, const double& inv)
  {
    const __m128d R = _mm_set1_pd(rv), I = _mm_set1_pd(inv);
    for (int i = 0; i < 3; i++) St(r, i, _mm_mul_pd(_mm_sub_pd(L(a, i), _mm_mul_pd(R, L(b, i))), I));
  }
  static void rquot(double* r, const double& rv, const double* b, const double& inv)
  {
    const __m128d R = _mm_set1_pd(rv), I = _mm_set1_pd(inv);
    for (int i = 0; i < 3; i++)
      St(r, i, _mm_mul_pd(_mm_xor_pd(_mm_mul_pd(R, L(b, i)), sgn()), I));
  }
  static void addprod(double* r, const double* a, const double& av, const double* b, const double& bv)
  {
    const __m128d A = _mm_set1_pd(av), B = _mm_set1_pd(bv);
    for (int i = 0; i < 3; i++)
      St(r, i, _mm_add_pd(L(r, i), _mm_add_pd(_mm_mul_pd(L(a, i), B), _mm_mul_pd(A, L(b, i)))));
  }
  static void addlscale(double* r, const double& k, const double* a)
  { const __m128d K = _mm_set1_pd(k); for (int i = 0; i < 3; i++) St(r, i, _mm_add_pd(L(r, i), _mm_mul_pd(K, L(a, i)))); }
  static void addscale(double* r, const double* a, const double& k)
  { const __m128d K = _mm_set1_pd(k); for (int i = 0; i < 3; i++) St(r, i, _mm_add_pd(L(r, i), _mm_mul_pd(L(a, i), K))); }
};
#endif
} // namespace detail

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

  Dual& operator+=(const Dual& b) { v += b.v; detail::Lanes<N, S>::add(d, d, b.d); return *this; }
  Dual& operator-=(const Dual& b) { v -= b.v; detail::Lanes<N, S>::sub(d, d, b.d); return *this; }
  Dual& operator*=(const Dual& b)
  {
    detail::Lanes<N, S>::prod(d, d, v, b.d, b.v);
    v *= b.v;
    return *this;
  }
  Dual& operator/=(const Dual& b)
  {
    const S inv = S(1.0)/b.v;
    v = v/b.v;                                     // the value op of the double path
    detail::Lanes<N, S>::quot(d, d, v, b.d, inv);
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
  detail::Lanes<N, S>::neg(r.d, a.d);
  return r;
}

template <int N, class S>
inline Dual<N, S> operator+(const Dual<N, S>& a, const Dual<N, S>& b)
{
  Dual<N, S> r(uninit_t(), a.v + b.v);
  detail::Lanes<N, S>::add(r.d, a.d, b.d);
  return r;
}
template <int N, class S>
inline Dual<N, S> operator-(const Dual<N, S>& a, const Dual<N, S>& b)
{
  Dual<N, S> r(uninit_t(), a.v - b.v);
  detail::Lanes<N, S>::sub(r.d, a.d, b.d);
  return r;
}
template <int N, class S>
inline Dual<N, S> operator*(const Dual<N, S>& a, const Dual<N, S>& b)
{
  Dual<N, S> r(uninit_t(), a.v * b.v);
  detail::Lanes<N, S>::prod(r.d, a.d, a.v, b.d, b.v);
  return r;
}
template <int N, class S>
inline Dual<N, S> operator/(const Dual<N, S>& a, const Dual<N, S>& b)
{
  Dual<N, S> r(uninit_t(), a.v / b.v);
  const S inv = S(1.0)/b.v;
  detail::Lanes<N, S>::quot(r.d, a.d, r.v, b.d, inv);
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
  detail::Lanes<N, S>::neg(r.d, b.d);
  return r;
}
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> operator*(const Dual<N, S>& a, A b)
{
  Dual<N, S> r(uninit_t(), a.v * b);
  detail::Lanes<N, S>::scale(r.d, a.d, S(b));
  return r;
}
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> operator*(A a, const Dual<N, S>& b)
{
  Dual<N, S> r(uninit_t(), a * b.v);
  detail::Lanes<N, S>::lscale(r.d, S(a), b.d);
  return r;
}
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> operator/(const Dual<N, S>& a, A b)
{
  Dual<N, S> r(uninit_t(), a.v / b);
  detail::Lanes<N, S>::divs(r.d, a.d, S(b));
  return r;
}
template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>
inline Dual<N, S> operator/(A a, const Dual<N, S>& b)
{
  Dual<N, S> r(uninit_t(), a / b.v);                         // d(a/b) = -(a/b) db / b
  const S inv = S(1.0)/b.v;
  detail::Lanes<N, S>::rquot(r.d, r.v, b.d, inv);
  return r;
}

// ----------------------------------------------------- fused accumulate ---
// addMul(r, a, b) is r += a*b without the Dual temporary: the product's value and
// lanes are formed exactly as operator* forms them and then added to r exactly as
// operator+= adds them (two IEEE steps, no FMA), so the result is bit-identical.
// r must not alias a or b. -DLADRUNO_DUAL_NO_FUSED spells it as r += a*b (the
// reference build of the WP-313 bit check).
inline void addMul(double& r, double a, double b) { r += a*b; }
#ifdef LADRUNO_DUAL_NO_FUSED
template <int N, class S>
inline void addMul(Dual<N, S>& r, const Dual<N, S>& a, const Dual<N, S>& b) { r += a*b; }
template <int N, class S>
inline void addMul(Dual<N, S>& r, double a, const Dual<N, S>& b) { r += a*b; }
template <int N, class S>
inline void addMul(Dual<N, S>& r, const Dual<N, S>& a, double b) { r += a*b; }
#else
template <int N, class S>
inline void addMul(Dual<N, S>& r, const Dual<N, S>& a, const Dual<N, S>& b)
{ detail::Lanes<N, S>::addprod(r.d, a.d, a.v, b.d, b.v); r.v += a.v*b.v; }
template <int N, class S>
inline void addMul(Dual<N, S>& r, double a, const Dual<N, S>& b)
{ detail::Lanes<N, S>::addlscale(r.d, S(a), b.d); r.v += a*b.v; }
template <int N, class S>
inline void addMul(Dual<N, S>& r, const Dual<N, S>& a, double b)
{ detail::Lanes<N, S>::addscale(r.d, a.d, S(b)); r.v += a.v*b; }
#endif

// ------------------------------------------------ comparisons (on value) ---
#define LADRUNO_DUAL_CMP(OP)                                                          \
  template <int N, class S>                                                           \
  inline bool operator OP(const Dual<N, S>& a, const Dual<N, S>& b) { return a.v OP b.v; } \
  template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>                           \
  inline bool operator OP(const Dual<N, S>& a, A b) { return a.v OP b; }              \
  template <int N, class S, class A, LADRUNO_DUAL_ARITH(A)>                           \
  inline bool operator OP(A a, const Dual<N, S>& b) { return a OP b.v; }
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
  detail::Lanes<N, S>::scale(r.d, a.d, k);
  return r;
}
template <int N, class S>
inline Dual<N, S> exp(const Dual<N, S>& a)
{
  using ::exp;
  Dual<N, S> r(uninit_t(), exp(a.v));
  detail::Lanes<N, S>::scale(r.d, a.d, r.v);
  return r;
}
template <int N, class S>
inline Dual<N, S> log(const Dual<N, S>& a)
{
  using ::log;
  Dual<N, S> r(uninit_t(), log(a.v));
  const S inv = S(1.0)/a.v;
  detail::Lanes<N, S>::scale(r.d, a.d, inv);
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
  detail::Lanes<N, S>::scale(r.d, a.d, k);
  return r;
}
template <int N, class S>
inline Dual<N, S> sin(const Dual<N, S>& a)
{
  using ::sin; using ::cos;
  Dual<N, S> r(uninit_t(), sin(a.v));
  const S c = cos(a.v);
  detail::Lanes<N, S>::scale(r.d, a.d, c);
  return r;
}
template <int N, class S>
inline Dual<N, S> cos(const Dual<N, S>& a)
{
  using ::sin; using ::cos;
  Dual<N, S> r(uninit_t(), cos(a.v));
  const S s = -sin(a.v);
  detail::Lanes<N, S>::scale(r.d, a.d, s);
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

#undef LADRUNO_DUAL_ARITH

} // namespace ladruno_dual

#endif
