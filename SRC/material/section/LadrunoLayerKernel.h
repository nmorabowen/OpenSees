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

// The sums of a layered shell section, without OpenSees (#1765).
//
//   strain of a layer    e(z) = e0 - z k          the sign of OpenSees: k is opposite to the moment
//   resultants           N = sum w s,  M = sum w z s
//   tangent              dN = A de0 - B dk,  dM = B de0 - D dk,   A, B, D = sum w (1, z, z^2) C
//   fold                 a law that is affine in a step, s = s_n + C (e - e_n), gives its sums once for the step:
//                        R(E) = R_n + K (E - E_n)
//
// Order of the eight: xx yy xy of the membrane, xx yy xy of the curvature, xz, yz. C is row major and need not be symmetric.
// T is double, or a dual number in the tests (tests/ladruno_layered_shell_check.cpp).

#ifndef LadrunoLayerKernel_h
#define LadrunoLayerKernel_h

namespace LadrunoLayers {

template <class T> inline void strainAt(const T* E, double z, T* e)
{
  for (int i = 0; i < 3; ++i) e[i] = E[i] - z * E[i + 3];
}

template <class T> struct Resultants {   // N, M
  T N[3], M[3];
  void zero() { for (int i = 0; i < 3; ++i) N[i] = M[i] = T(0.0); }
  void add(const T* s, double w, double z)
  {
    for (int i = 0; i < 3; ++i) { const T f = w * s[i]; N[i] += f; M[i] += z * f; }
  }
  void addBar(const T& s, double w, double z, int axis, const double* m)   // s m, and m is an axis if axis >= 0
  {
    const T f = w * s;
    if (axis >= 0) { N[axis] += f; M[axis] += z * f; }
    else for (int i = 0; i < 3; ++i) { const T g = m[i] * f; N[i] += g; M[i] += z * g; }
  }
};

struct Moduli {
  double A[9], B[9], D[9];
  void zero() { for (int i = 0; i < 9; ++i) A[i] = B[i] = D[i] = 0.0; }
  void add(const double* C, double w, double z)
  {
    for (int i = 0; i < 9; ++i) { const double f = w * C[i], g = z * f; A[i] += f; B[i] += g; D[i] += z * g; }
  }
  void addBar(double E, double w, double z, int axis, const double* m)
  {
    const double f = w * E;
    if (axis >= 0) { const int i = 4 * axis; A[i] += f; B[i] += z * f; D[i] += z * z * f; }
    else {
      double C[9];
      for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) C[3 * i + j] = E * m[i] * m[j];
      add(C, w, z);
    }
  }
  void add(const Moduli& o) { for (int i = 0; i < 9; ++i) { A[i] += o.A[i]; B[i] += o.B[i]; D[i] += o.D[i]; } }

  template <class T> void apply(const T* d, Resultants<T>& R) const   // R += K d
  {
    for (int i = 0; i < 3; ++i) {
      const double *a = A + 3 * i, *b = B + 3 * i, *c = D + 3 * i;
      R.N[i] += (a[0] * d[0] + a[1] * d[1] + a[2] * d[2]) - (b[0] * d[3] + b[1] * d[4] + b[2] * d[5]);
      R.M[i] += (b[0] * d[0] + b[1] * d[1] + b[2] * d[2]) - (c[0] * d[3] + c[1] * d[4] + c[2] * d[5]);
    }
  }

  // the 8 x 8 matrix, column by column as Matrix holds it; gs: the shear stiffness across, for both directions
  void expand(double gs, double* K) const
  {
    for (int i = 0; i < 64; ++i) K[i] = 0.0;
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
      const int k = 3 * i + j;
      K[i + 8 * j] = A[k];
      K[i + 8 * (j + 3)] = -B[k];
      K[i + 3 + 8 * j] = B[k];
      K[i + 3 + 8 * (j + 3)] = -D[k];
    }
    K[6 + 8 * 6] = K[7 + 8 * 7] = gs;
  }
};

struct Fold {
  Resultants<double> R0;
  Moduli K;
  double En[6];
  template <class T> void eval(const T* E, Resultants<T>& R) const
  {
    T d[6];
    for (int i = 0; i < 6; ++i) d[i] = E[i] - En[i];
    for (int i = 0; i < 3; ++i) { R.N[i] = T(R0.N[i]); R.M[i] = T(R0.M[i]); }
    K.apply(d, R);
  }
};

} // namespace LadrunoLayers

#endif
