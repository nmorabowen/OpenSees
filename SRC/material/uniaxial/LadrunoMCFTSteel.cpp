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

// Ladruno WP-254 (program #1131): see LadrunoMCFTSteel.h.

#include "LadrunoMCFTSteel.h"

#include <Vector.h>
#include <Channel.h>
#include <classTags.h>
#include <elementAPI.h>
#include <OPS_Globals.h>
#include <LadrunoOptSpec.h>
#include <Parameter.h>      // Ladruno WP-302b
#include <Information.h>    // Ladruno WP-302b

#include <string.h>
#include <cmath>

using ladruno_mcft::Steel;

void* OPS_LadrunoMCFTSteel()
{
  static const char* OWNER = "LadrunoMCFTSteel";
  if (OPS_GetNumRemainingInputArgs() < 3) {
    opserr << "ERROR uniaxialMaterial LadrunoMCFTSteel: want  uniaxialMaterial LadrunoMCFTSteel $tag "
              "$fy $fu [-Es $Es] [-esh $esh] [-esu $esu]\n";
    return 0;
  }
  int tag, one = 1;
  if (OPS_GetIntInput(&one, &tag) < 0) {
    opserr << "ERROR uniaxialMaterial LadrunoMCFTSteel: invalid $tag\n";
    return 0;
  }
  double d2[2]; int two = 2;
  if (OPS_GetDoubleInput(&two, d2) < 0) {
    opserr << "ERROR uniaxialMaterial LadrunoMCFTSteel " << tag << ": want $fy $fu\n";
    return 0;
  }
  Steel S;
  S.fy = d2[0]; S.fu = d2[1];
  while (OPS_GetNumRemainingInputArgs() > 0) {
    const char* opt = OPS_GetString();
    const ladruno_opt::OptSpec* o = ladruno_opt::find(ladruno_opt::kLadrunoMCFTSteelOptions, opt);
    if (o == 0) { ladruno_opt::reportUnknown("LadrunoMCFTSteel", tag, opt, ladruno_opt::kLadrunoMCFTSteelOptions); return 0; }
    if (!ladruno_opt::haveValues(OWNER, tag, *o)) return 0;
    double v;
    if (OPS_GetDoubleInput(&one, &v) < 0) {
      opserr << "ERROR uniaxialMaterial LadrunoMCFTSteel " << tag << ": " << opt << " wants a number\n";
      return 0;
    }
    if      (strcmp(opt, "-Es") == 0)  S.Es = v;
    else if (strcmp(opt, "-esh") == 0) S.esh = v;
    else if (strcmp(opt, "-esu") == 0) S.esu = v;
    else { ladruno_opt::reportUnhandled(OWNER, tag, opt); return 0; }
  }
  if (!(S.fy > 0.0) || !(S.fu >= S.fy) || !(S.Es > 0.0) || !(S.esh > S.fy / S.Es) || !(S.esu > S.esh)) {
    opserr << "ERROR uniaxialMaterial LadrunoMCFTSteel " << tag << ": want fy > 0, fu >= fy, Es > 0 and "
              "fy/Es < esh < esu\n";
    return 0;
  }
  return new LadrunoMCFTSteel(tag, S);
}

LadrunoMCFTSteel::LadrunoMCFTSteel(int tag, const Steel& s)
  : UniaxialMaterial(tag, MAT_TAG_LadrunoMCFTSteel), steel(s),
    epC(0.0), epsC(0.0), epsT(0.0), sigT(0.0), EtT(s.Es), snap(0)
{
}

LadrunoMCFTSteel::LadrunoMCFTSteel()
  : UniaxialMaterial(0, MAT_TAG_LadrunoMCFTSteel), steel(),
    epC(0.0), epsC(0.0), epsT(0.0), sigT(0.0), EtT(0.0), snap(0)
{
}

LadrunoMCFTSteel::~LadrunoMCFTSteel()
{
  if (snap != 0) delete snap;   // Ladruno WP-302b
}

int
LadrunoMCFTSteel::setTrialStrain(double strain, double)
{
  if (!std::isfinite(strain)) return -1;
  epsT = strain;
  sigT = ladruno_mcft::steelStress(steel, epsT, epC, &EtT);
  return 0;
}

int
LadrunoMCFTSteel::commitState(void)
{
  epC = epsT - sigT / steel.Es;
  epsC = epsT;
  return 0;
}

int
LadrunoMCFTSteel::revertToLastCommit(void)
{
  return this->setTrialStrain(epsC);
}

int
LadrunoMCFTSteel::revertToStart(void)
{
  epC = epsC = 0.0;
  return this->setTrialStrain(0.0);
}

UniaxialMaterial*
LadrunoMCFTSteel::getCopy(void)
{
  LadrunoMCFTSteel* c = new LadrunoMCFTSteel(this->getTag(), steel);
  c->epC = epC; c->epsC = epsC;
  c->epsT = epsT; c->sigT = sigT; c->EtT = EtT;
  return c;
}

int
LadrunoMCFTSteel::sendSelf(int commitTag, Channel& theChannel)
{
  Vector d(9);
  d(0) = this->getTag();
  d(1) = steel.fy; d(2) = steel.fu; d(3) = steel.Es; d(4) = steel.esh; d(5) = steel.esu;
  d(6) = epC; d(7) = epsC; d(8) = epsT;
  if (theChannel.sendVector(this->getDbTag(), commitTag, d) < 0) {
    opserr << "LadrunoMCFTSteel::sendSelf - failed to send data\n";
    return -1;
  }
  return 0;
}

int
LadrunoMCFTSteel::recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker&)
{
  Vector d(9);
  if (theChannel.recvVector(this->getDbTag(), commitTag, d) < 0) {
    opserr << "LadrunoMCFTSteel::recvSelf - failed to recv data\n";
    return -1;
  }
  this->setTag((int)d(0));
  steel.fy = d(1); steel.fu = d(2); steel.Es = d(3); steel.esh = d(4); steel.esu = d(5);
  epC = d(6); epsC = d(7);
  return this->setTrialStrain(d(8));
}

// Ladruno WP-302b: ladrunoSnapshot. The committed state is (epC, epsC); the
// trial outputs are kept as the commit left them, not recomputed: a re-trial
// at epsC with the committed epC can land on the other side of the backbone
// clip and change EtT, which the next step's predictor reads.
int
LadrunoMCFTSteel::setParameter(const char** argv, int argc, Parameter& param)
{
  int snapOp = LadrunoStateSlots<SnapSaved>::claim(snap, argv, argc);
  if (snapOp == LadrunoStateSlots<SnapSaved>::PROBE)
    return LadrunoSnapshotProbe::vouch(param, static_cast<UniaxialMaterial*>(this));
  if (snapOp != 0)
    return param.addObject(LadrunoStateSlots<SnapSaved>::ID0 + snapOp, this);
  return -1;
}

int
LadrunoMCFTSteel::updateParameter(int parameterID, Information&)
{
  const int id0 = LadrunoStateSlots<SnapSaved>::ID0;
  if (snap == 0 || parameterID <= id0 || parameterID > id0 + 3) return -1;
  if (parameterID == id0 + LadrunoStateSlots<SnapSaved>::SAVE) {
    SnapSaved& s = snap->saveSlot();
    s.epC = epC; s.epsC = epsC;
    s.epsT = epsT; s.sigT = sigT; s.EtT = EtT;
    return 0;
  }
  if (parameterID == id0 + LadrunoStateSlots<SnapSaved>::RESTORE) {
    const SnapSaved* s = snap->find();
    if (s == 0) {
      opserr << "LadrunoMCFTSteel (tag " << this->getTag() << ") ladrunoRestoreState: no saved state '"
             << snap->slot().c_str() << "'\n";
      return -1;
    }
    epC = s->epC; epsC = s->epsC;
    epsT = s->epsT; sigT = s->sigT; EtT = s->EtT;
    return 0;
  }
  snap->clear();
  return 0;
}

void
LadrunoMCFTSteel::Print(OPS_Stream& s, int)
{
  s << "LadrunoMCFTSteel, tag: " << this->getTag() << "  fy " << steel.fy << "  fu " << steel.fu
    << "  Es " << steel.Es << "  esh " << steel.esh << "  esu " << steel.esu
    << "  (committed plastic strain " << epC << ")" << endln;
}
