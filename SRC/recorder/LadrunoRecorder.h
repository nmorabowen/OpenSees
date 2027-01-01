/* ********************************************************************** **
**  Ladruno recorder — modular sibling of MPCORecorder (frozen).     **
**  `recorder ladruno`: schema-v1 .ladruno files — INFO, one             **
**  MODEL_STAGE per topology change, node/element/domain/region results  **
**  as chunked [T x nIds x nComp] series, envelopes, per-rank part files. **
**                                                                        **
**  All reusable machinery lives in namespace ladruno (Ladruno_*.h) to avoid  **
**  ODR clashes with the frozen MPCORecorder translation unit.            **
** ********************************************************************** */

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

#ifndef LadrunoRecorder_h
#define LadrunoRecorder_h

#include <Recorder.h>

class Domain;
class Channel;
class FEM_ObjectBroker;

class LadrunoRecorder : public Recorder
{
	friend void* OPS_LadrunoRecorder();

public:
	LadrunoRecorder();
	~LadrunoRecorder();

	int record(int commitTag, double timeStamp);
	virtual int restart(void);
	virtual int domainChanged(void);
	virtual int setDomain(Domain& theDomain);
	virtual int sendSelf(int commitTag, Channel& theChannel);
	virtual int recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker& theBroker);

private:
	int initialize();
	int writeModel();
	int writeModelNodes();
	int writeModelElements();
	int writeModelSets();
	// Ladruno (ADR-73 P4): write-once MODEL/OVERLAYS topology rows for the
	// -overlay channels (resolves the overlay pattern list; fatal-if-none for
	// bare -overlay). Mirrors writeModelSets().
	int writeModelOverlays();
	int writeModelLocalAxes();
	int writeSections();

	int initNodeSources();
	int initElementSources();
	int initDomainSources();
	int initOverlaySources();          // Ladruno (ADR-73 P4)
	int recordResultsOnNodes();
	int recordResultsOnElements();
	int recordResultsOnDomain();
	int recordResultsOnOverlays();     // Ladruno (ADR-73 P4)

	// helpers (operate on the channel at the given index in m_data, so the
	// header never has to name private_data's nested channel types)
	void recordModeChannel(int node_channel_index);
	void ensureModesGroup(int node_channel_index);   // WP-233
	void writeElementColumnMap(int elem_channel_index);

	int clearSources();
	// Write the deferred ENVELOPES datasets for every channel (EnvelopeSink::finalize;
	// a no-op for StreamingSink). Called on the -flush cadence in envelope mode (an
	// in-place rewrite, ADR D7 / WP-164), at a stage change and once more at teardown.
	void finalizeAllSinks();
	// WP-164: H5Fflush + restart the -flush cadence clock.
	void flushFile();

	// WP-233 (#1082): the SWMR lifecycle. The file is in SWMR-write mode except
	// during a LAYOUT STEP: a recorded step that creates objects (a stage's
	// first step, the KIND rewrite, a modes snapshot, an envelope created late).
	// openLayout(): if armed, flush, release every sink's handles, close the file
	// (which clears its SWMR flags) and reopen it read-write. closeLayout():
	// flush, release, H5Fstart_swmr_write, reacquire, append the held rows, flush.
	// Both return false after disabling the recorder (it never writes on
	// without SWMR).
	bool openLayout();
	bool closeLayout();
	bool anySinkNeedsLayout() const;
	void releaseAllHandles();
	bool reacquireAllHandles();
	void disableRecorder(const char* why);
	// WP-233: decide before recording whether this step takes a modes snapshot
	// (moved out of recordResultsOnNodes, so the layout step is known up front).
	void detectEigenChange();
	// WP-165 (R6) / WP-1528 (R4): hash of the node/element/pressure-constraint
	// set (tags and monotonic Domain serial numbers; returns 0 if any object
	// carries serial 0 so it always counts as changed). A domain-change stamp
	// move rebuilds the MODEL_STAGE only when this changed.
	unsigned long long topologyFingerprint() const;

	class private_data;
	private_data* m_data;
};

#endif // LadrunoRecorder_h
