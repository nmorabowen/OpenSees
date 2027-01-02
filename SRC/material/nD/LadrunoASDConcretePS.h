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

// WP-260s: the native plane-stress view of ASDConcrete3D -implex, chosen with
//
//   nDMaterial ASDConcrete3D $tag $E $v ... -implex ... -nativePlaneStress
//
// ASDConcrete3D::getCopy("PlaneStress") then returns this class in place of the generic PlaneStressMaterial wrapper. The
// law is the same one, evaluated without iterations (LadrunoASDConcretePSKernel.h). `nDMaterial PlaneStress $tag $asd`
// still builds the wrapper, with or without the flag: it is the reference in tests.
//
// It differs from the wrapper in round-off, and in the points listed in
// Ladruno_implementation/260s_asd_plane_stress_kernel.md: it keeps the crack planes that plane stress can reach (z and
// the ones whose normal is in the plane), so the "-avg" outputs, which average over all planes of the 3D law, are refused.
//
// A point owns one block of memory. What does not change from point to point (parameters, regularized hardening laws,
// crack normals) is shared by all points with the same options and the same characteristic length.

#ifndef LadrunoASDConcretePS_h
#define LadrunoASDConcretePS_h

#include <algorithm>
#include <memory>
#include <vector>

#include <ASDConcrete3DMaterial.h>
#include <LadrunoASDConcretePSKernel.h>
#include <Matrix.h>
#include <NDMaterial.h>
#include <Vector.h>

class LadrunoASDConcretePS : public NDMaterial
{
 public:
  LadrunoASDConcretePS();
  // A new, virgin point with the options of the 3D material. 0 (and a message) if it cannot stand in for the wrapper.
  static LadrunoASDConcretePS* create(ASDConcrete3DMaterial& law);

  const char* getClassType(void) const { return "LadrunoASDConcretePS"; }
  double getRho(void) { return rho; }

  int setTrialStrain(const Vector& v);
  int setTrialStrain(const Vector& v, const Vector& r);
  int setTrialStrainIncr(const Vector& v);
  int setTrialStrainIncr(const Vector& v, const Vector& r);
  const Vector& getStrain(void);
  const Vector& getStress(void);
  const Matrix& getTangent(void);
  const Matrix& getInitialTangent(void);

  int commitState(void);
  int revertToLastCommit(void);
  int revertToStart(void);

  NDMaterial* getCopy(void);
  NDMaterial* getCopy(const char* code);
  const char* getType(void) const { return "PlaneStress"; }
  int getOrder(void) const { return 3; }
  void Print(OPS_Stream& s, int flag = 0);

  // Everything a trial writes is in the instance; the shared model is read-only once built.
  bool ladrunoThreadSafeUpdate(void) const { return true; }
  bool ladrunoThreadSafeForm(void) const { return true; }
  // getStress and getTangent return what the last call on this instance stored (WP-308).
  bool ladrunoResponseStored(void) const { return true; }

  int sendSelf(int commitTag, Channel& theChannel);
  int recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker& theBroker);

  int setParameter(const char** argv, int argc, Parameter& param);
  int updateParameter(int parameterID, Information& info);
  Response* setResponse(const char** argv, int argc, OPS_Stream& output);
  int getResponse(int responseID, Information& matInformation);

  struct Options {   // the options of the 3D material and its laws before regularization; read-only once built
    int tag = 0;
    // the numbers of the 3D material, in wire order
    enum { E0, V0, ETA, KC, TOL, TLIM, ALPHA, LCHREF, SMOOTH, CDF, SR0, SREPS0, FCFT, ND };
    double d[ND] = {};
    int nct = 0, ncc = 0;
    bool control = false, clockStep = false, autoReg = false;
    // Before regularization. They never go through the storage of the 3D law, which keeps one law per tag for the whole
    // process: after a restore that can be another concrete's.
    ASDConcrete3DMaterial::HardeningLaw ht, hc;
    ASDConcrete3DMaterial::CrackPlanes pt, pc;           // the planes of the 3D law, for the outputs

    bool same(const Options& o) const
    {
      const auto law = [](const ASDConcrete3DMaterial::HardeningLaw& a, const ASDConcrete3DMaterial::HardeningLaw& b) {
        if (a.points().size() != b.points().size() || a.strainTolerance() != b.strainTolerance()
            || a.stressTolerance() != b.stressTolerance()) return false;
        for (std::size_t i = 0; i < a.points().size(); ++i) {
          const auto& p = a.points()[i];
          const auto& q = b.points()[i];
          if (p.x != q.x || p.y != q.y || p.d != q.d || p.q != q.q) return false;
        }
        return true;
      };
      return tag == o.tag && std::equal(d, d + ND, o.d) && nct == o.nct && ncc == o.ncc && control == o.control
          && clockStep == o.clockStep && autoReg == o.autoReg && law(ht, o.ht) && law(hc, o.hc);
    }
  };

  struct Model {   // read-only: the laws for one characteristic length and the parameters of the kernel
    std::shared_ptr<const Options> opt;
    double E = 0.0, v = 0.0, lch = 0.0;   // lch = 0: the laws as given
    ASDConcrete3DMaterial::HardeningLaw ht, hc;
    std::vector<LadrunoASDConcretePSKernel::LawPoint> lawT, lawC;
    std::vector<double> normal[4];
    LadrunoASDConcretePSKernel::Params P;
    int nT = 1, nC = 1;                   // crack-plane strains per law

    Model() = default;
    Model(const Model&) = delete;         // P points into the vectors
    Model& operator=(const Model&) = delete;

    // The one model for these options, elastic constants and characteristic length. Thread safe: the first trial of a
    // point, which finds its characteristic length, can run in a threaded element loop.
    static std::shared_ptr<const Model> get(const std::shared_ptr<const Options>& o, double E, double v, double lch);
    static std::shared_ptr<const Model> make(const std::shared_ptr<const Options>& o, double E, double v, double lch);
  };

  // The number of a parameter of this law that one point can take, or -1 (#1765: a section that keeps the points itself
  // takes the parameters itself).
  static int parameterNumber(const char* name);

  enum { ERROR_TOO_LARGE = -10 };   // what -implexControl returns; the number of the 3D law

  // The section LadrunoLayeredShell keeps the state of its points in one block and runs the kernel over it. For all that is
  // not the kernel (outputs, records) it fills an object of this class and asks it: LadrunoLayeredShell::window, ::take.
  friend class LadrunoLayeredShell;

 private:
  static constexpr int kInline = 18;   // crack-plane strains kept in the object: two laws, up to 4 divisions every 90 deg

  void setModel(const std::shared_ptr<const Model>& m);
  void allocatePlanes();
  void setElastic();
  double* planes(bool tension);
  const double* planes(bool tension) const;
  void regularize();
  void strainMeasure(double& xt, double& xc) const;
  double opening(bool tension) const;
  ASDConcrete3DMaterial::CrackPlanes crackPlanes(bool tension) const;   // for the outputs: the unreachable ones are 0
  int reachable(bool tension, std::size_t plane) const;                 // slot of a plane of the 3D law, or -1
  bool output(int id, Vector& out) const;

  std::shared_ptr<const Model> model;
  LadrunoASDConcretePSKernel::State st;       // committed state
  LadrunoASDConcretePSKernel::Secant K;       // the law of the step, for the extrapolation factor below
  double factor = 0.0;
  bool secantValid = false;                   // false after a commit or a change of E or v: K then still holds the
                                              // tangent of the last trial, which is what getTangent reports
  double eps[3] = { 0.0, 0.0, 0.0 };
  double sig[3] = { 0.0, 0.0, 0.0 };
  double small[kInline];
  std::vector<double> big;                    // instead of small, for finer crack planes
  double rho = 0.0;
  double lch = 1.0;
  double dtime = 0.0, dtimeCommit = 0.0, dtime0 = 0.0;
  double dtBar = 0.0, dcBar = 0.0;            // total damages of the last evaluation
  double implexError = 0.0;
  bool dtimeUser = false;
  bool commitDone = false;
  bool regularized = false;
};

#endif
