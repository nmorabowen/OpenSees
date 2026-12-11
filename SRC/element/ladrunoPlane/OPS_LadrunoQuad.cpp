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

// Parser/factory for LadrunoQuad (Ladruno fork). Flag-based:
//   element LadrunoQuad tag n1 n2 n3 n4 matTag
//       <-formulation std|bbar|ssp|eas> <-type PlaneStrain|PlaneStress|AxiSymmetric>
//       <-geom linear|finite> <-thick t> <-rho r> <-body b1 b2> <-pressure p>
// -type AxiSymmetric (alias AxiSymmetric2D; WP-294 gap G21): x = r, y = z, axis
//   x = 0; -thick is the subtended angle theta in radians (default 1 = per radian);
//   std | bbar and -geom linear only (ssp, eas, -geom finite and -bulkViscosity
//   are refused here, each with its reason).

#include <LadrunoQuad.h>
#include <NDMaterial.h>
#include <FiniteStrainND2DMaterial.h>   // Ladruno (ADR 70): -geom finite material check
#include <elementAPI.h>
#include <string.h>

void *OPS_LadrunoQuad()
{
  int ndm = OPS_GetNDM();
  int ndf = OPS_GetNDF();
  if (ndm != 2 || ndf != 2) {
    opserr << "WARNING LadrunoQuad -- model ndm/ndf not 2/2\n";
    return 0;
  }

  if (OPS_GetNumRemainingInputArgs() < 6) {
    opserr << "WARNING insufficient arguments\n";
    opserr << "Want: element LadrunoQuad tag n1 n2 n3 n4 matTag "
              "<-formulation std|bbar|ssp|eas> <-type PlaneStrain|PlaneStress|AxiSymmetric> "
              "<-geom linear|finite> <-thick t> <-rho r> <-body b1 b2> <-pressure p> "
              "<-hourglassFloor f> <-hgDamage gauss|centroid> <-hgLegacy>\n";
    return 0;
  }

  int idata[5];
  bool massCacheOn = true;   // Ladruno (ADR-77 G2 ext): default on, guard-checked
  double hgFloor = LadrunoQuad::kHgFloorDefault;   // Ladruno (C1): ssp Tier-A floor
  int hgDamageMode = 1;                            // Ladruno (C1): 1 gauss | 0 centroid
  int num = 5;
  if (OPS_GetIntInput(&num, idata) < 0) {
    opserr << "WARNING LadrunoQuad -- invalid tag/node integers\n";
    return 0;
  }

  int matTag;
  num = 1;
  if (OPS_GetIntInput(&num, &matTag) < 0) {
    opserr << "WARNING LadrunoQuad -- invalid matTag\n";
    return 0;
  }
  NDMaterial *mat = OPS_getNDMaterial(matTag);
  if (mat == 0) {
    opserr << "WARNING LadrunoQuad -- material " << matTag << " not found\n";
    return 0;
  }

  // defaults
  double thk = 1.0, rho = 0.0, b1 = 0.0, b2 = 0.0, pressure = 0.0;
  double bvB1 = 0.0, bvB2 = 0.0;   // Ladruno (W2-E1): explicit bulk-viscosity coeffs (off by default)
  char typeBuf[24];
  strcpy(typeBuf, "PlaneStrain");
  LadrunoQuad::Formulation form = LadrunoQuad::Formulation::STD;
  LadrunoQuad::Geom geom = LadrunoQuad::Geom::LINEAR;   // Ladruno (ADR 70)

  while (OPS_GetNumRemainingInputArgs() > 0) {
    const char *opt = OPS_GetString();

    if (strcmp(opt, "-thick") == 0 || strcmp(opt, "-thickness") == 0) {
      num = 1;
      if (OPS_GetDoubleInput(&num, &thk) < 0) { opserr << "WARNING LadrunoQuad -- bad -thick\n"; return 0; }

    } else if (strcmp(opt, "-type") == 0) {
      const char *t = OPS_GetString();
      if (strcmp(t, "PlaneStrain") == 0 || strcmp(t, "PlaneStrain2D") == 0)
        strcpy(typeBuf, "PlaneStrain");
      else if (strcmp(t, "PlaneStress") == 0 || strcmp(t, "PlaneStress2D") == 0)
        strcpy(typeBuf, "PlaneStress");
      else if (strcmp(t, "AxiSymmetric") == 0 || strcmp(t, "AxiSymmetric2D") == 0)
        strcpy(typeBuf, "AxiSymmetric");   // Ladruno WP-294 (G21)
      else { opserr << "WARNING LadrunoQuad -- unknown -type " << t
                    << " (want PlaneStrain|PlaneStress|AxiSymmetric)\n"; return 0; }

    } else if (strcmp(opt, "-formulation") == 0 || strcmp(opt, "-form") == 0) {
      const char *f = OPS_GetString();
      if (strcmp(f, "std") == 0)       form = LadrunoQuad::Formulation::STD;
      else if (strcmp(f, "bbar") == 0) form = LadrunoQuad::Formulation::BBAR;
      else if (strcmp(f, "ssp") == 0)  form = LadrunoQuad::Formulation::SSP;
      else if (strcmp(f, "eas") == 0)  form = LadrunoQuad::Formulation::EAS;
      else { opserr << "WARNING LadrunoQuad -- unknown -formulation " << f << "\n"; return 0; }

    } else if (strcmp(opt, "-geom") == 0) {
      const char *gopt = OPS_GetString();
      if (strcmp(gopt, "linear") == 0)      geom = LadrunoQuad::Geom::LINEAR;
      else if (strcmp(gopt, "finite") == 0) geom = LadrunoQuad::Geom::FINITE;
      else { opserr << "WARNING LadrunoQuad -- unknown -geom " << gopt
                    << " (want linear|finite)\n"; return 0; }

    } else if (strcmp(opt, "-rho") == 0) {
      num = 1;
      if (OPS_GetDoubleInput(&num, &rho) < 0) { opserr << "WARNING LadrunoQuad -- bad -rho\n"; return 0; }

    } else if (strcmp(opt, "-body") == 0) {
      double bb[2];
      num = 2;
      if (OPS_GetDoubleInput(&num, bb) < 0) { opserr << "WARNING LadrunoQuad -- bad -body\n"; return 0; }
      b1 = bb[0]; b2 = bb[1];

    } else if (strcmp(opt, "-pressure") == 0) {
      num = 1;
      if (OPS_GetDoubleInput(&num, &pressure) < 0) { opserr << "WARNING LadrunoQuad -- bad -pressure\n"; return 0; }

    } else if (strcmp(opt, "-hourglassFloor") == 0 || strcmp(opt, "-hgFloor") == 0) {
      // Ladruno (C1): floor of s = max(floor, 1 - omega) on the ssp hourglass Kstab.
      // 1e-4 default; 0.01 = pre-C1 fork (-hgLegacy); 1 = stock SSPquad (no damage scaling).
      num = 1;
      if (OPS_GetDoubleInput(&num, &hgFloor) < 0 || hgFloor < 0.0 || hgFloor > 1.0) {
        opserr << "WARNING LadrunoQuad -- -hourglassFloor needs a value in [0, 1]\n";
        return 0;
      }
    } else if (strcmp(opt, "-hgDamage") == 0) {
      const char *m = OPS_GetString();
      if (strcmp(m, "gauss") == 0)         hgDamageMode = 1;
      else if (strcmp(m, "centroid") == 0) hgDamageMode = 0;
      else { opserr << "WARNING LadrunoQuad -- -hgDamage wants gauss|centroid\n"; return 0; }
    } else if (strcmp(opt, "-hgLegacy") == 0) {
      hgFloor = LadrunoQuad::kHgFloorLegacy;   // Ladruno (C1): the pre-C1 Tier-A exactly:
      hgDamageMode = 0;                        // 0.01 floor + centroid-only damage
    } else if (strcmp(opt, "-noMassCache") == 0) {
      massCacheOn = false;   // Ladruno (ADR-77 G2 ext): A/B escape
    } else if (strcmp(opt, "-bulkViscosity") == 0 || strcmp(opt, "-bv") == 0) {
      // Ladruno (W2-E1): explicit bulk viscosity reads TWO doubles (linear b1,
      // quadratic b2). Both must be >= 0; a negative coeff is warned and ignored.
      if (OPS_GetNumRemainingInputArgs() < 2) {
        opserr << "WARNING LadrunoQuad -- -bulkViscosity needs two values (b1 b2)\n";
        return 0;
      }
      double bv[2] = { 0.0, 0.0 };
      num = 2;
      if (OPS_GetDoubleInput(&num, bv) < 0) { opserr << "WARNING LadrunoQuad -- bad -bulkViscosity\n"; return 0; }
      if (bv[0] < 0.0) { opserr << "WARNING LadrunoQuad -- -bulkViscosity b1 < 0; ignoring (b1=0)\n"; bv[0] = 0.0; }
      if (bv[1] < 0.0) { opserr << "WARNING LadrunoQuad -- -bulkViscosity b2 < 0; ignoring (b2=0)\n"; bv[1] = 0.0; }
      bvB1 = bv[0];
      bvB2 = bv[1];

    } else {
      opserr << "WARNING LadrunoQuad -- ignoring unknown option " << opt << "\n";
    }
  }

  // Ladruno WP-294 (G21): the AxiSymmetric lanes are std and bbar, small strain. Each
  // other lane is refused with its reason (an element is never built that would run a
  // planar formula on an axisymmetric mesh).
  if (strcmp(typeBuf, "AxiSymmetric") == 0) {
    if (form == LadrunoQuad::Formulation::SSP || form == LadrunoQuad::Formulation::EAS) {
      opserr << "WARNING LadrunoQuad " << idata[0] << " -- -type AxiSymmetric supports "
                "-formulation std|bbar only: the ssp hourglass stabilisation and the eas Q1/E4 "
                "modes are derived for planar fields (no hoop term); refused\n";
      return 0;
    }
    if (geom == LadrunoQuad::Geom::FINITE) {
      opserr << "WARNING LadrunoQuad " << idata[0] << " -- -type AxiSymmetric is small strain "
                "only: '-geom finite' carries a 2x2 F with no hoop stretch F_tt = 1 + u_r/R; "
                "refused\n";
      return 0;
    }
    if (bvB1 > 0.0 || bvB2 > 0.0) {
      opserr << "WARNING LadrunoQuad " << idata[0] << " -- -type AxiSymmetric does not carry "
                "-bulkViscosity (the volumetric rate would need the v_r/r hoop term); refused\n";
      return 0;
    }
  }

  if (form == LadrunoQuad::Formulation::BBAR && strcmp(typeBuf, "PlaneStress") == 0) {
    opserr << "WARNING LadrunoQuad -- '-formulation bbar' is for PlaneStrain only "
              "(volumetric locking is a plane-strain/incompressible issue)\n";
    return 0;
  }

  // Ladruno (ADR 70): -geom finite is wired only for std/bbar (ssp/eas single-point
  // finite lanes stay reserved). The material must be a FiniteStrainND2DMaterial —
  // checked at setDomain for a clear runtime error.
  if (geom == LadrunoQuad::Geom::FINITE &&
      form != LadrunoQuad::Formulation::STD &&
      form != LadrunoQuad::Formulation::BBAR) {
    opserr << "WARNING LadrunoQuad -- '-geom finite' is supported only with "
              "-formulation std|bbar (ssp/eas + finite are reserved, ADR 70)\n";
    return 0;
  }

  // Ladruno (ADR 70): -geom finite is plane-strain only. formFinite's current
  // volume weight dv = J·detJ0·thickness·w carries the in-plane Jacobian J but
  // holds the thickness fixed — it omits the out-of-plane stretch λ = F_33 that a
  // finite plane-stress state develops (thickness thins under stretch). Under
  // PlaneStrain λ ≡ 1 so the weight is exact; under PlaneStress it is not. Refuse
  // here — before the element exists — rather than assemble a silently wrong
  // finite plane-stress residual/tangent.
  if (geom == LadrunoQuad::Geom::FINITE && strcmp(typeBuf, "PlaneStress") == 0) {
    opserr << "WARNING LadrunoQuad -- '-geom finite' is PlaneStrain only "
              "(finite plane-stress omits the thickness stretch lambda in the "
              "volume weight; use -type PlaneStrain, ADR 70)\n";
    return 0;
  }

  // Ladruno (ADR 70): -geom finite drives the material by the deformation gradient
  // (setTrialF), so the material MUST be a FiniteStrainND2DMaterial (e.g.
  // LogStrain2D). Reject here — before the element exists — so a misuse can never
  // reach the assembly with a non-finite material.
  if (geom == LadrunoQuad::Geom::FINITE &&
      dynamic_cast<FiniteStrainND2DMaterial *>(mat) == 0) {
    opserr << "WARNING LadrunoQuad -- '-geom finite' needs a FiniteStrainND2DMaterial "
              "(e.g. LogStrain2D); material " << matTag << " is not one\n";
    return 0;
  }

  // Ladruno (W2-E1): explicit bulk viscosity is wired only through the std/bbar
  // kernel (the SSP/EAS single-point lanes do not carry the bv force block). Strip
  // the coeffs (with a diagnostic) for any other formulation so Print stays honest.
  // Mirrors the LadrunoBrick guard.
  if ((bvB1 > 0.0 || bvB2 > 0.0) &&
      form != LadrunoQuad::Formulation::STD &&
      form != LadrunoQuad::Formulation::BBAR) {
    opserr << "WARNING LadrunoQuad " << idata[0]
           << " -- -bulkViscosity is only supported with -formulation std|bbar; "
              "ignoring it for this formulation\n";
    bvB1 = bvB2 = 0.0;
  }

  // Ladruno (ADR 70): the explicit bulk-viscosity force block lives only in the
  // small-strain resisting-force path; strip it (with a diagnostic) under -geom
  // finite so Print stays honest.
  if ((bvB1 > 0.0 || bvB2 > 0.0) && geom == LadrunoQuad::Geom::FINITE) {
    opserr << "WARNING LadrunoQuad " << idata[0]
           << " -- -bulkViscosity is not applied with -geom finite; ignoring it\n";
    bvB1 = bvB2 = 0.0;
  }

  LadrunoQuad *theEle = new LadrunoQuad(idata[0], idata[1], idata[2], idata[3], idata[4],
                         *mat, typeBuf, thk, form, geom, rho, b1, b2, pressure,
                         bvB1, bvB2);   // Ladruno (ADR 70) geom; (W2-E1) bulk-viscosity
  // Ladruno WP-294 (G21): a material that refused its copy (e.g. LadrunoHS -vertical 3 in
  // any 2D view, a material with no AxiSymmetric view) refuses the element. Before
  // WP-294 the constructor called exit(-1) and the interpreter died.
  if (!theEle->constructedOK()) {
    opserr << "WARNING LadrunoQuad " << idata[0] << " -- not created (material " << matTag
           << " gave no usable " << typeBuf << " copy)\n";
    delete theEle;
    return 0;
  }
  theEle->setMassCache(massCacheOn);    // Ladruno (ADR-77 G2 ext): transient, unserialized
  theEle->setHourglassFloor(hgFloor);   // Ladruno (C1): serialized (sendSelf data(15))
  theEle->setHourglassDamageMode(hgDamageMode);   // before setDomain builds the shadows
  return theEle;
}
