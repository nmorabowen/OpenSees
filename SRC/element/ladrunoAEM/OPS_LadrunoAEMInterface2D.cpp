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

// Ladruno: OPS parser for LadrunoAEMInterface2D (Mode-A 2D AEM spring-interface element).
//
//   element LadrunoAEMInterface2D tag iNode jNode p0x p0y p1x p1y thickness nSprings
//       [-E E] [-G G]
//       [-concrete ft fc epsC0 epsCu tau0 mu resShear epsSep tSoftEps]
//       [-compactEps epsR] [-compactRatio k]
//       [-gf Gf] [-gfII GfII] [-principal Vi Vj] [-wSep wSep] [-minStiff factor]
//       [-shearLocking] [-gridShear] [-noCorot] [-noKg] [-keepRebarOnSep]
//       [-rebar rx ry area ax ay Es Gs fy fu hardening epsU wShear soften] ...

#include "LadrunoAEMInterface2D.h"

#include <Domain.h>
#include <LadrunoThreads.h>
#include <Node.h>
#include <OPS_Globals.h>
#include <elementAPI.h>

#include <atomic>
#include <cmath>
#include <cstring>
#include <vector>

void* OPS_LadrunoAEMInterface2D(void)
{
  const int ndm = OPS_GetNDM();
  const int ndf = OPS_GetNDF();
  if (ndm != 2 || ndf != 3) {
    opserr << "WARNING LadrunoAEMInterface2D: requires model ndm == 2 and ndf == 3 (got ndm="
           << ndm << ", ndf=" << ndf << ")\n";
    return nullptr;
  }

  if (OPS_GetNumRemainingInputArgs() < 9) {
    opserr << "WARNING LadrunoAEMInterface2D: insufficient args\n"
           << "Want: element LadrunoAEMInterface2D tag iNode jNode "
           << "p0x p0y p1x p1y thickness nSprings "
           << "[-E E] [-G G] [-concrete ft fc epsC0 epsCu tau0 mu resShear epsSep tSoftEps] "
           << "[-compactEps epsR] [-compactRatio k] "
           << "[-gf Gf] [-gfII GfII] [-principal Vi Vj] [-wSep wSep] [-minStiff factor] "
           << "[-shearLocking] [-gridShear] [-noCorot] [-noKg] [-keepRebarOnSep] "
           << "[-rebar rx ry area ax ay Es Gs fy fu hardening epsU wShear soften]\n";
    return nullptr;
  }

  int idata[3];
  int num = 3;
  if (OPS_GetIntInput(&num, idata) < 0) {
    opserr << "WARNING LadrunoAEMInterface2D: invalid tag / iNode / jNode\n";
    return nullptr;
  }
  const int tag = idata[0];
  const int iNode = idata[1];
  const int jNode = idata[2];

  double gdata[5];
  num = 5;
  if (OPS_GetDoubleInput(&num, gdata) < 0) {
    opserr << "WARNING LadrunoAEMInterface2D: invalid p0x p0y p1x p1y thickness\n";
    return nullptr;
  }
  const double p0[2] = {gdata[0], gdata[1]};
  const double p1[2] = {gdata[2], gdata[3]};
  const double thickness = gdata[4];

  int nSprings = 0;
  num = 1;
  if (OPS_GetIntInput(&num, &nSprings) < 0) {
    opserr << "WARNING LadrunoAEMInterface2D: invalid nSprings\n";
    return nullptr;
  }

  const double faceLen = std::hypot(p1[0] - p0[0], p1[1] - p0[1]);
  if (!(faceLen > 1.0e-12)) {
    opserr << "WARNING LadrunoAEMInterface2D " << tag
           << ": degenerate interface face length (" << faceLen << " <= 1e-12)\n";
    return nullptr;
  }
  if (!(thickness > 0.0)) {
    opserr << "WARNING LadrunoAEMInterface2D " << tag
           << ": thickness must be > 0 (got " << thickness << ")\n";
    return nullptr;
  }
  if (nSprings < 1) {
    opserr << "WARNING LadrunoAEMInterface2D " << tag
           << ": nSprings must be >= 1 (got " << nSprings << ")\n";
    return nullptr;
  }

  LadrunoAEMKernel2D::MatrixMat2D mat;
  bool hasConcrete = false;
  bool hasCompactEps = false;
  bool hasCompactRatio = false;
  bool hasGf = false;
  bool hasGfII = false;
  bool hasPrincipal = false;
  double volI = 0.0;
  double volJ = 0.0;
  bool shearLocking = false;
  bool gridShear = false;
  bool corotational = true;
  bool includeKg = true;
  bool cutRebarOnMatrixSep = true;
  std::vector<LadrunoAEMInterface2D::RebarInput> rebars;

  while (OPS_GetNumRemainingInputArgs() > 0) {
    const char* opt = OPS_GetString();
    if (opt == nullptr) {
      opserr << "WARNING LadrunoAEMInterface2D " << tag
             << ": expected option flag\n";
      return nullptr;
    }

    if (std::strcmp(opt, "-E") == 0) {
      num = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetDoubleInput(&num, &mat.E) < 0) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag << ": -E wants 1 value\n";
        return nullptr;
      }
    } else if (std::strcmp(opt, "-G") == 0) {
      num = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetDoubleInput(&num, &mat.G) < 0) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag << ": -G wants 1 value\n";
        return nullptr;
      }
    } else if (std::strcmp(opt, "-concrete") == 0) {
      double cdata[9];
      num = 9;
      if (OPS_GetNumRemainingInputArgs() < 9 || OPS_GetDoubleInput(&num, cdata) < 0) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag
               << ": -concrete wants 9 values "
               << "(ft fc epsC0 epsCu tau0 mu resShear epsSep tSoftEps)\n";
        return nullptr;
      }
      mat.kind = LadrunoAEMKernel2D::MAT_CONCRETE;
      hasConcrete = true;
      mat.ft = cdata[0];
      mat.fc = cdata[1];
      mat.eps_c0 = cdata[2];
      mat.eps_cu = cdata[3];
      mat.tau0 = cdata[4];
      mat.mu = cdata[5];
      mat.res_shear_factor = cdata[6];
      mat.eps_sep = cdata[7];
      mat.tension_softening_eps = cdata[8];
      std::string concreteReason;
      if (!LadrunoAEM::checkConcreteParams(
              mat.ft, mat.fc, mat.eps_c0, mat.eps_cu, mat.tau0, mat.mu,
              mat.res_shear_factor, mat.eps_sep, mat.tension_softening_eps, &concreteReason)) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag
               << ": " << concreteReason.c_str() << "\n";
        return nullptr;
      }
    } else if (std::strcmp(opt, "-compactEps") == 0) {
      num = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 ||
          OPS_GetDoubleInput(&num, &mat.compact_eps) < 0 ||
          !std::isfinite(mat.compact_eps) || !(mat.compact_eps > 0.0)) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag
               << ": -compactEps requires a finite positive strain in [2.5*epsCu, 1)\n";
        return nullptr;
      }
      hasCompactEps = true;
    } else if (std::strcmp(opt, "-compactRatio") == 0) {
      num = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 ||
          OPS_GetDoubleInput(&num, &mat.compact_ratio) < 0) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag
               << ": -compactRatio wants 1 value\n";
        return nullptr;
      }
      hasCompactRatio = true;
    } else if (std::strcmp(opt, "-gf") == 0) {
      num = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetDoubleInput(&num, &mat.Gf) < 0 ||
          !std::isfinite(mat.Gf) || !(mat.Gf > 0.0)) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag << ": -gf wants finite Gf > 0\n";
        return nullptr;
      }
      hasGf = true;
    } else if (std::strcmp(opt, "-gfII") == 0) {
      num = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetDoubleInput(&num, &mat.GfII) < 0 ||
          !std::isfinite(mat.GfII) || !(mat.GfII > 0.0)) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag
               << ": -gfII requires a finite positive value\n";
        return nullptr;
      }
      hasGfII = true;
    } else if (std::strcmp(opt, "-principal") == 0) {
      double vdata[2];
      num = 2;
      if (OPS_GetNumRemainingInputArgs() < 2 || OPS_GetDoubleInput(&num, vdata) < 0 ||
          !std::isfinite(vdata[0]) || !std::isfinite(vdata[1]) ||
          !(vdata[0] > 0.0) || !(vdata[1] > 0.0)) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag
               << ": -principal requires two finite positive block volumes Vi Vj (m^3)\n";
        return nullptr;
      }
      hasPrincipal = true;
      mat.principal = true;
      volI = vdata[0];
      volJ = vdata[1];
    } else if (std::strcmp(opt, "-wSep") == 0) {
      num = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetDoubleInput(&num, &mat.w_sep) < 0 ||
          !std::isfinite(mat.w_sep) || !(mat.w_sep > 0.0)) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag << ": -wSep wants finite wSep > 0\n";
        return nullptr;
      }
    } else if (std::strcmp(opt, "-minStiff") == 0) {
      num = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 ||
          OPS_GetDoubleInput(&num, &mat.min_stiff_factor) < 0) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag
               << ": -minStiff wants 1 value\n";
        return nullptr;
      }
      if (!std::isfinite(mat.min_stiff_factor) || !(mat.min_stiff_factor >= 0.0)) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag
               << ": -minStiff must be finite and >= 0 (got " << mat.min_stiff_factor << ")\n";
        return nullptr;
      }
    } else if (std::strcmp(opt, "-shearLocking") == 0) {
      shearLocking = true;
    } else if (std::strcmp(opt, "-gridShear") == 0) {
      gridShear = true;
    } else if (std::strcmp(opt, "-noCorot") == 0) {
      corotational = false;
    } else if (std::strcmp(opt, "-noKg") == 0) {
      includeKg = false;
    } else if (std::strcmp(opt, "-keepRebarOnSep") == 0) {
      cutRebarOnMatrixSep = false;
    } else if (std::strcmp(opt, "-rebar") == 0) {
      double rdata[13];
      num = 13;
      if (OPS_GetNumRemainingInputArgs() < 13 || OPS_GetDoubleInput(&num, rdata) < 0) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag
               << ": -rebar wants 13 values "
               << "(rx ry area ax ay Es Gs fy fu hardening epsU wShear soften)\n";
        return nullptr;
      }
      LadrunoAEMInterface2D::RebarInput rb;
      rb.pt[0] = rdata[0];
      rb.pt[1] = rdata[1];
      rb.area = rdata[2];
      rb.axis[0] = rdata[3];
      rb.axis[1] = rdata[4];
      rb.mat.Es = rdata[5];
      rb.mat.Gs = rdata[6];
      rb.mat.fy = rdata[7];
      rb.mat.fu = rdata[8];
      rb.mat.hardening = rdata[9];
      rb.mat.eps_u = rdata[10];
      rb.mat.shear_weight = rdata[11];
      rb.mat.softening_factor = rdata[12];
      const double axisLen = std::hypot(rb.axis[0], rb.axis[1]);
      if (!(rb.area > 0.0) || !(axisLen > 1.0e-12) || !(rb.mat.Es > 0.0) ||
          !(rb.mat.Gs >= 0.0) || !(rb.mat.fy > 0.0) || !(rb.mat.fu > 0.0) ||
          !(rb.mat.hardening >= 0.0 && rb.mat.hardening < 1.0) ||
          !(rb.mat.eps_u > 0.0) || !(rb.mat.shear_weight >= 0.0) ||
          !(rb.mat.softening_factor >= 0.0)) {
        opserr << "WARNING LadrunoAEMInterface2D " << tag
               << ": invalid -rebar parameter values\n";
        return nullptr;
      }
      rebars.push_back(rb);
    } else {
      opserr << "WARNING LadrunoAEMInterface2D " << tag
             << ": unknown option '" << opt << "'\n";
      return nullptr;
    }
  }

  if (shearLocking && gridShear) {
    opserr << "WARNING LadrunoAEMInterface2D " << tag
           << ": -gridShear cannot be combined with -shearLocking\n";
    return nullptr;
  }
  if (!std::isfinite(mat.E) || !(mat.E > 0.0)) {
    opserr << "WARNING LadrunoAEMInterface2D " << tag
           << ": E must be finite and > 0 (got " << mat.E << ")\n";
    return nullptr;
  }
  if (!std::isfinite(mat.G) || !(mat.G >= 0.0)) {
    opserr << "WARNING LadrunoAEMInterface2D " << tag
           << ": G must be finite and >= 0 (got " << mat.G << ")\n";
    return nullptr;
  }
  if (hasGfII && (!hasConcrete || !hasGf)) {
    opserr << "WARNING LadrunoAEMInterface2D " << tag
           << ": -gfII requires both -concrete and -gf\n";
    return nullptr;
  }
  if (hasCompactEps || hasCompactRatio) {
    std::string compactReason;
    if (!LadrunoAEM::checkCompaction(
            hasConcrete, mat.eps_cu, mat.compact_eps, mat.compact_ratio,
            true, &compactReason)) {
      opserr << "WARNING LadrunoAEMInterface2D " << tag
             << ": " << compactReason.c_str() << "\n";
      return nullptr;
    }
  }
  if (hasPrincipal) {
    if (ladruno_parallelBuild()) {
      opserr << "WARNING LadrunoAEMInterface2D " << tag
             << ": -principal is refused in OpenSeesSP / OpenSeesMP: a block on a partition "
                "boundary would miss faces\n";
      return nullptr;
    }
    if (!hasConcrete || !hasGf) {
      opserr << "WARNING LadrunoAEMInterface2D " << tag
             << ": -principal requires both -concrete and -gf\n";
      return nullptr;
    }
    if (!(mat.tau0 > 0.0)) {
      opserr << "WARNING LadrunoAEMInterface2D " << tag
             << ": -principal requires tau0 > 0 (got tau0=" << mat.tau0 << ")\n";
      return nullptr;
    }
    if (!(mat.G > 0.0)) {
      opserr << "WARNING LadrunoAEMInterface2D " << tag
             << ": -principal requires G > 0 (got G=" << mat.G << ")\n";
      return nullptr;
    }
    if (!LadrunoAEM::checkPrincipalTau0Floor(mat.tau0, mat.mu, mat.ft)) {
      opserr << "WARNING LadrunoAEMInterface2D " << tag
             << ": -principal requires tau0 >= mu * ft (got tau0=" << mat.tau0
             << " < mu*ft=" << (mat.mu * mat.ft) << ")\n";
      return nullptr;
    }
  }
  if (hasConcrete && hasGf && !(mat.ft > 0.0)) {
    opserr << "WARNING LadrunoAEMInterface2D " << tag
           << ": -gf requires ft > 0 (got ft=" << mat.ft << ")\n";
    return nullptr;
  }
  if (hasConcrete &&
      !LadrunoAEM::checkConcreteCompressionModulus(mat.E, mat.fc, mat.eps_c0)) {
    opserr << "WARNING LadrunoAEMInterface2D " << tag
           << ": inconsistent concrete parameters (E * eps_c0 = "
           << (mat.E * mat.eps_c0) << " < fc = " << mat.fc
           << "); initial modulus E cannot reach peak fc at eps_c0\n";
    return nullptr;
  }

  if (hasConcrete) {
    mat.kind = LadrunoAEMKernel2D::MAT_CONCRETE;
  } else if (hasGf) {
    mat.kind = LadrunoAEMKernel2D::MAT_GF_ONLY;
    // Mode A (-gf without -concrete): keep built-in fc reachable by initial E at eps_c0
    // so the compression envelope stays continuous and passive when E < fc/eps_c0.
    if (mat.E > 0.0 && mat.eps_c0 > 0.0) {
      const double eEc0 = mat.E * mat.eps_c0;
      if (mat.fc > eEc0) {
        mat.fc = eEc0;
      }
    }
  } else {
    mat.kind = LadrunoAEMKernel2D::MAT_ELASTIC;
  }

  // Fail closed immediately on snap-back violation if nodes exist.
  if (mat.kind == LadrunoAEMKernel2D::MAT_CONCRETE ||
      mat.kind == LadrunoAEMKernel2D::MAT_GF_ONLY) {
    if (mat.Gf > 0.0) {
      Domain* theDomain = OPS_GetDomain();
      if (theDomain != nullptr) {
        Node* nI = theDomain->getNode(iNode);
        Node* nJ = theDomain->getNode(jNode);
        if (nI != nullptr && nJ != nullptr) {
          const Vector& ci = nI->getCrds();
          const Vector& cj = nJ->getCrds();
          if (ci.Size() == 2 && cj.Size() == 2) {
            const double sx = p1[0] - p0[0];
            const double sy = p1[1] - p0[1];
            const double n0x = sy / faceLen;
            const double n0y = -sx / faceLen;
            const double L = std::fabs((cj(0) - ci(0)) * n0x + (cj(1) - ci(1)) * n0y);
            if (L > 1.0e-12) {
              double lMax = 0.0;
              if (mat.kind == LadrunoAEMKernel2D::MAT_CONCRETE) {
                double cf = 1.0;
                if (gridShear) {
                  cf = 2.0;
                } else if (shearLocking && mat.E > 0.0 && faceLen > 0.0) {
                  cf = 1.0 / ((mat.G * L * L) / (mat.E * faceLen * faceLen) + 0.5);
                  if (cf > 1.0) cf = 1.0;
                }
                const double Gs = mat.G * cf;
                std::string guardReason;
                if (!LadrunoAEM::checkP4aSnapBackGuard(
                        L, mat.E, Gs, mat.ft, mat.tau0, mat.Gf, mat.GfII, &lMax, &guardReason,
                        shearLocking, cf, mat.principal, mat.mu)) {
                  opserr << "WARNING LadrunoAEMInterface2D " << tag
                         << ": " << guardReason.c_str() << "\n";
                  return nullptr;
                }
              } else if (!LadrunoAEMKernel2D::checkSnapBackGuard2D(
                             L, mat.E, mat.ft, mat.Gf, &lMax)) {
                opserr << "WARNING LadrunoAEMInterface2D " << tag
                       << ": snap-back violation (L=" << L
                       << " >= 2*E*G_f/ft^2=" << lMax
                       << "); refine block size or increase -gf\n";
                return nullptr;
              }
            }
          }
        }
      }
    } else if (mat.kind == LadrunoAEMKernel2D::MAT_CONCRETE) {
      static std::atomic<bool> warned2DNoGf{false};
      if (!warned2DNoGf.exchange(true)) {
        opserr << "NOTE LadrunoAEMInterface2D: -concrete without -gf uses block-size-dependent "
                  "strain softening; pass -gf Gf for mesh-objective fracture\n";
      }
    }
  }

  LadrunoAEMInterface2D* ele = new LadrunoAEMInterface2D(
      tag,
      iNode,
      jNode,
      p0,
      p1,
      thickness,
      nSprings,
      mat,
      shearLocking,
      corotational,
      includeKg,
      cutRebarOnMatrixSep,
      rebars,
      gridShear,
      volI,
      volJ);
  if (ele == nullptr) {
    opserr << "WARNING LadrunoAEMInterface2D " << tag
           << ": out of memory creating element\n";
    return nullptr;
  }
  return ele;
}
