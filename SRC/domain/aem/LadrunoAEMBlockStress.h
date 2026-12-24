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

// Ladruno (ADR-310 P4b): Domain-owned post-commit block-stress pass for
// Mode-A AEM faces with `-principal`.
//
// Runs once per Domain::commit() after the element commitState() loop and
// refusal check, before contact, recorders, and commitTag++. When a model has
// no `-principal` faces and topology has not changed, onDomainCommit() is a
// four-comparison inline no-op.

#ifndef LadrunoAEMBlockStress_h
#define LadrunoAEMBlockStress_h

#include <cstdint>
#include <unordered_set>
#include <vector>

class Domain;
class Element;
class LadrunoAEMInterface2D;
class LadrunoAEMInterface3D;

class LadrunoAEMBlockStress
{
 public:
  LadrunoAEMBlockStress();
  ~LadrunoAEMBlockStress();

  // Called by Domain::domainChange() whenever elements, nodes, or constraints
  // are added or removed.
  void markDirty(void) { dirty_ = true; }

  // Called at the top of Domain::commit() before nodes or elements commit so a
  // refused volume leaves the model unchanged. Inline 3-comparison no-op while
  // the model does not change.
  int preCommit(Domain* domain, int eleGen, int geoTag)
  {
    if (!dirty_ && lastEleGen_ == eleGen && lastGeoTag_ == geoTag) {
      return 0;
    }
    return rebuild(domain, eleGen, geoTag);
  }

  // Called once per Domain::commit() after nodes and elements have committed
  // and passed the refusal check, before contact, recorders, and commitTag++.
  // Inline 1-comparison no-op when no `-principal` face exists.
  int postCommit(Domain* domain)
  {
    if (!hasPrincipal_) {
      return 0;
    }
    return postCommitSlow(domain);
  }

 private:
  struct Face2DEntry {
    LadrunoAEMInterface2D* ele = nullptr;
    int blockI = -1;
    int blockJ = -1;
    bool principal = false;
  };

  struct Face3DEntry {
    LadrunoAEMInterface3D* ele = nullptr;
    int blockI = -1;
    int blockJ = -1;
    bool principal = false;
  };

  struct BlockEntry {
    int nodeTag = 0;
    bool hasVol = false;
    double volume = 0.0;
    int firstEleTag = 0;
    uint8_t staticHeldMask = 0;  // bit d = global translation d held by SP/MP/EQ
  };

  struct NonAemTouch {
    Element* ele = nullptr;
    std::vector<int> blockIndices;
  };

  int postCommitSlow(Domain* domain);
  int rebuild(Domain* domain, int eleGen, int geoTag);

  bool dirty_;
  bool hasPrincipal_;
  int lastEleGen_;
  int lastGeoTag_;

  // One-time per-model notes (reset when Domain::clearAll deletes this object).
  bool notedGfII_;
  bool notedTau0_;
  bool notedNoUsable_;
  bool notedOpenVol_;
  bool notedClosedLargeVol_;

  // Blocks whose geometric volume has already been checked on their first commit
  // (reset only when Domain::clearAll deletes this object).
  std::unordered_set<int> checkedVolumeNodes2D_;
  std::unordered_set<int> checkedVolumeNodes3D_;

  std::vector<BlockEntry> blocks2D_;
  std::vector<Face2DEntry> faces2D_;
  std::vector<NonAemTouch> nonAem2D_;

  std::vector<BlockEntry> blocks3D_;
  std::vector<Face3DEntry> faces3D_;
  std::vector<NonAemTouch> nonAem3D_;
};

#endif  // LadrunoAEMBlockStress_h
