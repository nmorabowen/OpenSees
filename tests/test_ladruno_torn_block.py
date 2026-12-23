"""A `.ladruno` whose kill tore a metadata block loses no committed output (WP-1406, #1406).

On Linux a SIGKILL can stop a `write` at a page boundary: the block is then new up to the
cut and old after it, and its checksum fails. Reader rule step 4 (schema §7b.2) mends that
block on a COPY (`ladruno_format.mend_torn_block`). h5py only, no OpenSees: every byte an SWMR
writer hands the driver is logged (`hdf5_crash_replay.LogFile`), and the file is rebuilt as a
kill inside the last write leaves it. The real kills are in `test_ladruno_recorder_swmr.py`
and `test_ladruno_mpm_contracts_io.py`; the wide replays are the two `*_crash_replay.py`
scripts with `--tear`.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

h5py = pytest.importorskip("h5py")
np = pytest.importorskip("numpy")

ROOT = Path(__file__).resolve().parents[1]
for p in ("tests", "Ladruno_scripts/ladruno_recorder_tests", "Ladruno_scripts/mpm_crash_tests"):
    sys.path.insert(0, str(ROOT / p))
import hdf5_crash_replay as replay  # noqa: E402
import ladruno_format as lf  # noqa: E402

pytestmark = pytest.mark.zone_a
RESULT = "MODEL_STAGE[1]/RESULTS/ON_NODES/DISPLACEMENT"


@pytest.fixture(autouse=True)
def _one_attempt(monkeypatch):
    """No live writer will complete the block: one read attempt, not 30 (1 s). The replays
    set both names too; monkeypatch restores them."""
    monkeypatch.setattr(lf, "SWMR_READ_ATTEMPTS", 1)
    monkeypatch.setattr(lf, "_cuts", lf._cuts)


def _append(g, n, m):
    """Rows n .. m-1 (value = row + 1: a fill row would read 0), DATA first as the recorder."""
    for name in ("DATA", "TIME", "STEP"):
        g[name].resize(m, axis=0)
        g[name][n:m] = np.arange(n + 1, m + 1)


def _run(n, m, pad=0, chunk=1, **filters):
    """An SWMR writer with n flushed rows appends rows n .. m-1 and flushes. Returns the file
    before that append and the writes it makes, in order: [(offset, bytes)]."""
    log = replay.LogFile()
    fapl = h5py.h5p.create(h5py.h5p.FILE_ACCESS)
    fapl.set_fileobj_driver(h5py.h5fd.fileobj_driver, log)
    fapl.set_libver_bounds(h5py.h5f.LIBVER_LATEST, h5py.h5f.LIBVER_LATEST)
    with h5py.File(h5py.h5f.create(b"torn.ladruno", h5py.h5f.ACC_TRUNC, fapl=fapl)) as f:
        if pad:
            f.create_dataset("PAD", data=np.zeros(pad, "u1"))      # shifts what follows
            f.flush()
        g = f.create_group(RESULT)
        g.create_dataset("DATA", shape=(0,), maxshape=(None,), chunks=(chunk,), dtype="<f8", **filters)
        g.create_dataset("TIME", shape=(0,), maxshape=(None,), chunks=(1024,), dtype="<f8")
        g.create_dataset("STEP", shape=(0,), maxshape=(None,), chunks=(1024,), dtype="<i4")
        f.flush()
        f.swmr_mode = True
        if n:
            _append(g, 0, n)
            f.flush()
        before, start = bytes(log.buf), len(log.log)
        _append(g, n, m)
        f.flush()
        writes = [e[1:] for e in log.log[start:] if e[0] == "w" and e[1] > 0]
    return before, writes


def _torn_file(path, image, off, data, cut):
    """`image` with the write of `data` at `off` stopped at `cut`, as SWMR leaves the flags."""
    raw = bytearray(image) + bytes(max(0, cut - len(image)))
    raw[off:cut] = data[:cut - off]
    path.write_bytes(raw)
    lf.set_superblock(path, flags=0x05)


def _read(path, tmp_path):
    """(what was mended, committed rows, DATA, TIME, STEP) by the reader rule. The original is
    only read."""
    raw, mended = path.read_bytes(), None
    try:
        f = lf.open_ladruno(path)
    except lf.TornBlockError:
        mended = lf.repair_copy(path, tmp_path / "copy.ladruno")
        f = h5py.File(tmp_path / "copy.ladruno", "r")
    with f:
        n = lf.stage_report(f, swmr_armed=True)[0]["committed"]
        rows = [f[RESULT][k][:n] for k in ("DATA", "TIME", "STEP")]
    assert path.read_bytes() == raw
    return mended, n, rows


def test_a_length_split_at_a_page_boundary_is_restored(tmp_path):
    """255 -> 256 rows, the page ending after the length's low byte: the header on disk says
    0 rows. A new checksum alone would open it and lose all 255 committed rows."""
    pad = 0
    for _ in range(3):
        before, writes = _run(255, 256, pad)
        off, data = next((o, d) for o, d in writes if d[:4] == b"OHDR" and before[o:o + 4] == b"OHDR")
        at = off + next(i for i in range(len(data)) if data[i:i + 8] == (256).to_bytes(8, "little"))
        if at % 4096 == 4095:
            break
        pad = (pad + 4095 - at) % 4096 + 4096
    assert at % 4096 == 4095, "the length's low byte must end a page"
    image = bytearray(before)
    for o, d in writes[:[w[0] for w in writes].index(off)]:
        image.extend(bytes(max(0, o + len(d) - len(image))))
        image[o:o + len(d)] = d
    path = tmp_path / "torn.ladruno"
    _torn_file(path, image, off, data, at + 1)
    torn = path.read_bytes()
    assert int.from_bytes(torn[at:at + 8], "little") == 0

    with pytest.raises(lf.TornBlockError, match=r"DISPLACEMENT/\w+ .*repair_copy.*step 4"):
        lf.open_ladruno(path)
    with pytest.raises(lf.StageLayoutKilledError):          # the callers that handle step 3
        lf.open_ladruno(path)
    assert [p.split(":")[0] for p in lf.validate(path)] == ["FILE-KILLED"]
    mended, n, rows = _read(path, tmp_path)
    name = mended.partition(" of ")[2]
    assert mended.startswith("object header of /") and n == 255
    assert all(np.array_equal(r, np.arange(1, 256)) for r in rows)
    with h5py.File(tmp_path / "copy.ladruno", "r") as f:
        assert name.startswith(f"/{RESULT}/") and f[name].shape == (256,)


def test_a_length_is_never_restored_past_the_rows_written(tmp_path, monkeypatch):
    """The metadata cache can put DATA's and TIME's row 257 on disk while STEP's header, being
    written, still counts 256. Restoring 512 (the next length with STEP's new low byte that
    covers 257) would make STEP's row 257, never written, a committed 0."""
    path = tmp_path / "torn.ladruno"
    with h5py.File(path, "w", libver="latest") as f:
        g = f.create_group(RESULT)
        for name, rows in (("DATA", 257), ("TIME", 257), ("STEP", 256)):
            g.create_dataset(name, data=np.arange(1, rows + 1), maxshape=(None,), chunks=(1024,))
        at = h5py.h5o.get_info(g["STEP"].id).addr
    raw = bytearray(path.read_bytes())
    lo, end, _, messages = lf._header_blocks(raw, at)[0]
    dims = lf._chunked(raw, messages)[0]
    old = raw[:]
    old[dims:dims + 8] = (255).to_bytes(8, "little")
    old[end:end + 4] = lf.lookup3(bytes(old[lo:end])).to_bytes(4, "little")
    _torn_file(path, old, at, raw[at:end + 4], dims + 1)
    monkeypatch.setattr(lf, "_cuts", lambda lo, hi: [dims + 1] if lo < dims + 1 < hi else [])
    mended, n, rows = _read(path, tmp_path)
    assert mended == f"object header of /{RESULT}/STEP" and n == 256
    assert all(np.array_equal(r, np.arange(1, 257)) for r in rows)


# n committed rows, chunk (1,): the index holds 4 entries itself, then in data blocks it
# points to (up to 244), then in data blocks under super blocks, paged from entry 131,060 on
@pytest.mark.parametrize("n, m, kinds", [
    (0, 1, {"object header"}),                             # the first append
    (3, 4, {"index block", "index header", "object header"}),
    (4, 5, {"index block"}),                               # the first data block
    (244, 245, {"index block"}),                           # the first super block
    (254, 257, {"index data block", "index header", "object header"}),  # lengths and max_idx_set carry
    (308, 309, {"index super block"}),                     # a super block's second data block
])
def test_every_cut_of_every_block_keeps_the_committed_rows(tmp_path, monkeypatch, n, m, kinds):
    """Every write of an append, stopped at every byte it changes in a metadata block rewritten
    in place, and at five places in a new block or raw data, which nothing on disk points to
    (the reader is told the cut, as a page boundary tells it): the n flushed rows read, exact,
    and no other value."""
    image, writes = _run(n, m)
    image, path = bytearray(image), tmp_path / "torn.ladruno"
    seen, torn = set(), 0
    for off, data in writes:
        old = bytes(image[off:off + len(data)]).ljust(len(data), b"\0")
        places = [j for j in range(len(data) - 1) if old[j] != data[j]]
        if replay.write_kind(data) == "raw" or old[:4] != data[:4]:
            places = places[::max(1, len(places) // 5)]
        for j in places:
            cut = off + j + 1
            monkeypatch.setattr(lf, "_cuts", lambda lo, hi: [cut] if lo < cut < hi else [])
            _torn_file(path, image, off, data, cut)
            mended, rows_read, rows = _read(path, tmp_path)
            assert n <= rows_read <= m, (off, data[:4], j, mended)
            assert all(np.array_equal(r, np.arange(1, rows_read + 1)) for r in rows), (off, j, mended)
            seen.add((mended or "").partition(" of ")[0])
            torn += mended is not None
        image.extend(bytes(max(0, off + len(data) - len(image))))
        image[off:off + len(data)] = data
    assert kinds <= seen and torn >= 4, (seen, torn)


def test_a_torn_page_of_a_large_index_is_mended(tmp_path, monkeypatch):
    """Past 131,060 chunks a data block holds 2,048 entries in pages with a checksum each."""
    n = 131_070
    image, writes = _run(n, n + 2)
    image, path = bytearray(image), tmp_path / "torn.ladruno"
    pages = [(o, d) for o, d in writes if len(d) == 1024 * 8 + 4 and image[o:o + 8] == d[:8]]
    assert len(pages) == 1                                 # the page of 1,024 entries + checksum
    for off, data in writes:
        if (off, data) == pages[0]:
            changed = [j for j in range(len(data)) if image[off + j] != data[j]]
            for j in (changed[0], changed[8], changed[-2]):     # in an entry, between, checksum
                cut = off + j + 1
                monkeypatch.setattr(lf, "_cuts", lambda lo, hi: [cut] if lo < cut < hi else [])
                _torn_file(path, image, off, data, cut)
                mended, rows_read, rows = _read(path, tmp_path)
                assert mended == f"index data block page of /{RESULT}/DATA" and rows_read == n
                assert all(np.array_equal(r, np.arange(1, n + 1)) for r in rows)
            return
        image.extend(bytes(max(0, off + len(data) - len(image))))
        image[off:off + len(data)] = data


def test_a_chunk_entry_that_was_rewritten_is_refused_not_guessed(tmp_path, monkeypatch):
    """A deflated chunk still filling moves at every flush, and its index entry is rewritten
    in place. Cut inside, the entry names neither the old chunk nor the new one, and its
    committed rows cannot be recovered: the read raises, and never returns other values. (The
    writers keep every result out of this layout but the ones of #1416.)"""
    image, writes = _run(10, 11, chunk=64, compression="gzip", shuffle=True)
    image, path = bytearray(image), tmp_path / "torn.ladruno"
    refused = 0
    for off, data in writes:
        if data[:4] == b"EAIB":
            for j in (j for j in range(len(data) - 1) if image[off + j] != data[j]):
                cut = off + j + 1
                monkeypatch.setattr(lf, "_cuts", lambda lo, hi: [cut] if lo < cut < hi else [])
                _torn_file(path, image, off, data, cut)
                try:
                    _, rows_read, rows = _read(path, tmp_path)
                except (KeyError, OSError, ValueError) as e:
                    assert "incorrect metadata checksum" in str(e)
                    refused += 1
                    continue
                assert rows_read >= 10
                assert all(np.array_equal(r, np.arange(1, rows_read + 1)) for r in rows), j
        image.extend(bytes(max(0, off + len(data) - len(image))))
        image[off:off + len(data)] = data
    assert refused


def test_a_block_that_no_kill_tore_is_left_alone(tmp_path):
    """No page boundary inside the block: this is other damage, and a new checksum would only
    hide it. The copy stays unreadable there."""
    image, writes = _run(20, 21)
    off, data = next((o, d) for o, d in writes if d[:4] == b"OHDR" and len(d) < 1000)
    assert off // 4096 == (off + len(data)) // 4096
    path = tmp_path / "damaged.ladruno"
    _torn_file(path, image, off, data, off + len(data) - 2)
    with pytest.raises(lf.TornBlockError):
        lf.open_ladruno(path)
    assert lf.repair_copy(path, tmp_path / "copy.ladruno") is None
    with pytest.raises(ValueError, match="incorrect metadata checksum"):
        lf.recover_ladruno(path, tmp_path / "copy.ladruno")


@pytest.mark.parametrize("args, mended", [
    # three layout steps: a stage's link in the root, a snapshot's in MODES/DATA, the KIND
    ("--tear every --steps 9 --stage-every 6 --kind-rewrite --modes-every 4 --check-from 7 "
     "--check-to 8 --compress 0", ("(root)", "(DATA)", "(MODEL_STAGE)")),
    ("--tear page --steps 9 --stage-every 4 --check-from 5", ("(root)",)),
])
def test_a_recorder_run_torn_in_a_layout_step_keeps_every_stage(monkeypatch, capsys, args, mended):
    """The root's header names every stage: torn while a new stage is linked, it hid them
    all (2 of the 5 torn files of 1,656 real kills). Strict checks: recorder_crash_replay."""
    import recorder_crash_replay as rec
    monkeypatch.setattr(sys, "argv", ["replay", "--nodes", "8", "--results", "DISPLACEMENT:3",
                                      *args.split()])
    assert rec.main() == 0, capsys.readouterr().out
    out = capsys.readouterr().out
    assert all(f"object header {what}" in out for what in mended), out


def test_a_particle_run_torn_at_page_boundaries_keeps_every_output(monkeypatch, capsys):
    """Every page boundary inside every write of 26 outputs in two stages, by the particle
    file's rule (`hdf5_crash_replay --tear page`)."""
    monkeypatch.setattr(sys, "argv", ["replay", "--resets", "20", "--outputs", "26", "--tear", "page"])
    assert replay.main() == 0, capsys.readouterr().out
    out = capsys.readouterr().out
    assert "object header (root)" in out and "index data block (DATA)" in out, out
