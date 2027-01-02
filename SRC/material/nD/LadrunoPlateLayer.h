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

// What stands inside a layer of a shell section that is made for zero stress across it (#1765).
//
// PlateFromPlaneStress and PlateRebar answer it. A section that asks once, when it is built, can call the law inside directly
// and leave the adapter out of its loops; the adapter stays the owner of the law. Found with dynamic_cast, so that no base class
// of OpenSees changes; a material that does not have it is one that the section has to take as it is, or refuse.

#ifndef LadrunoPlateLayer_h
#define LadrunoPlateLayer_h

class NDMaterial;
class UniaxialMaterial;
class Vector;

class LadrunoPlateLayer
{
 public:
  struct Inside {
    NDMaterial* plane = 0;       // a plane-stress law of three components, with
    double shear = 0.0;          //   an elastic stiffness for the two shear strains across; or
    UniaxialMaterial* bar = 0;   // a bar: strain m . e and stress s m in the plane, nothing across,
    double m[3] = { 0., 0., 0. };   //   m = (c^2, s^2, c s), exact along the axes
    Vector* strain = 0;          // the five strains that the adapter shows; a section that calls the law directly fills them
  };
  virtual ~LadrunoPlateLayer() {}
  virtual Inside ladrunoInside(void) = 0;
};

#endif
