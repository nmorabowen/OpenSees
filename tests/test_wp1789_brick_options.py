"""#1789: the words after the material tag of stdBrick, bbarBrick and bbarBrickWithSensitivity.

Classic Tcl read -lumped only as the last word and the rest only when it was 2, 3 or 5 words long. Any other line made an
element without its body forces, its lumped mass or its damping, and without a message. Python wanted the three body
forces first and dropped the words it did not know. Both now read each word: three body forces, -lumped and -damp <tag>,
in any order. A word that is not understood, an option without its value and one or two body forces are errors that name
the element. Python still takes one or two right after the material tag.

One unit cube of density 2 tells what the element took, from statics:
  * the diagonal of its mass matrix is 2/8 = 0.25 lumped and 2/27 consistent;
  * each node reacts with 1/8 of the body force;
  * a secant stiffness damping of 0.03 multiplies the stiffness of a step dt by 1 + 0.03/dt.
Forms with -damp come last: a stressed stdBrick with a damping object leaves its damping stress to the next one without.

Measured wall time: about 1 s.
"""
import subprocess

import pytest

import opensees as ops
from _tcl_exe import tcl_exe

pytestmark = [pytest.mark.zone_a]

KINDS = ["stdBrick", "bbarBrick", "bbarBrickWithSensitivity"]
CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
DT, BETA = 0.1, 0.03
B = "0.8 1.6 -8."

# words -> body force, lumped, damped. First the forms that classic Tcl has always read.
FORMS = {
    "": (False, False, False),
    "-lumped": (False, True, False),
    B: (True, False, False),
    B + " -lumped": (True, True, False),
    "-damp 7": (False, False, True),
    "-damp 7 -lumped": (False, True, True),
    B + " -damp 7": (True, False, True),
    B + " -damp 7 -lumped": (True, True, True),
    "-damp 7 " + B: (True, False, True),
    "-damp 7 " + B + " -lumped": (True, True, True),
    "-lumped " + B: (True, True, False),
    "-lumped -damp 7": (False, True, True),
    B + " -lumped -damp 7": (True, True, True),
    "-lumped " + B + " -damp 7": (True, True, True),
    "-lumped -damp 7 " + B: (True, True, True),
    "-damp 7 -lumped " + B: (True, True, True),
}
# words -> what the message names
WRONG = {
    "-lumpd": "-lumpd",
    B + " -lumpd": "-lumpd",
    B + " lumped": "lumped",
    "0.8 x -8.": "x",
    B + " 2.5": "2.5",
    B + " " + B: "0.8",
    "-damp": "-damp",
    B + " -damp": "-damp",
    "-damp -lumped": "-damp",
    "-damp x": "-damp",
    "-damp 9": "-damp 9",
}
FEW = {"0.8": "1 of the three body forces", "0.8 1.6": "2 of the three body forces",
       "0.8 1.6 -lumped": "2 of the three body forces"}
# the same after an option: Python refuses these too
LATE = {"-lumped 0.8": "1 of the three body forces", "-lumped 0.8 1.6": "2 of the three body forces",
        "0.8 -lumped 1.6": "2 of the three body forces"}
LATE_DAMP = {"-damp 7 8": "1 of the three body forces", "-damp 7 0.8 1.6": "2 of the three body forces"}


def _forms(kind):
    plain = [w for w, form in FORMS.items() if not form[2]]
    return plain + [w for w in FORMS if w not in plain] if kind == "stdBrick" else plain


def _wrong(kind):
    if kind == "stdBrick":
        return {**WRONG, **LATE, **LATE_DAMP}
    none = "-damp: this element takes no damping object"   # said before the tag is looked at
    return {**{w: none if w.startswith("-damp") else named for w, named in WRONG.items()}, B + " -damp": none,
            **LATE, **{w: none for w, form in FORMS.items() if form[2]}}


def _check(words, got, plain):
    """got: as from _measure. plain: the stiffness without damping."""
    body, lumped, damped = FORMS[words]
    assert got[0] == pytest.approx(0.25 if lumped else 2.0 / 27.0, rel=1e-9), words
    assert got[1:4] == pytest.approx([-0.1, -0.2, 1.0] if body else [0.0] * 3, rel=1e-9, abs=1e-15), words
    assert got[4] == pytest.approx(plain * (1.0 + BETA / DT if damped else 1.0), rel=1e-9), words


# -- Python --------------------------------------------------------------------------------------------------------------

def _python(kind, words):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("ElasticIsotropic", 1, 1000.0, 0.3, 2.0)
    ops.damping("SecStif", 7, BETA)
    for n, x in enumerate(CUBE, 1):
        ops.node(n, *map(float, x))
        ops.fix(n, int(n > 1), 1, 1)
    ops.element(kind, 1, *range(1, 9), 1, *words)


def _words(text):
    """-damp takes an integer, the rest are numbers or names, as a Python script has them."""
    out = []
    for w in text.split():
        try:
            out.append(int(w) if out and out[-1] == "-damp" else float(w))
        except ValueError:
            out.append(w)
    return out


def _analysis(integrator, dt):
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormUnbalance", 1e30, 1)
    ops.algorithm("Linear")
    ops.integrator(*integrator)
    ops.analysis("Transient")
    assert ops.analyze(1, dt) == 0


def _measure():
    """M11, the reactions of node 1 and, from a step of Newmark with a unit load, the stiffness of node 1 in x."""
    ops.reactions()
    got = [ops.nodeReaction(1, d) for d in (1, 2, 3)]
    _analysis(("GimmeMCK", 1.0, 0.0, 0.0), 0.0)
    mass = ops.printA("-ret")[0]
    ops.wipeAnalysis()
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(1, 1.0, 0.0, 0.0)
    ops.eleLoad("-ele", 1, "-type", "-selfWeight", 0.0, 0.0, 0.0)   # takes the place of the body force
    _analysis(("Newmark", 0.5, 0.25), DT)
    return [mass, *got, 1.0 / ops.nodeDisp(1, 1) - 4.0 * mass / DT**2]


@pytest.mark.parametrize("kind", KINDS)
def test_python_reads_every_order(kind):
    _python(kind, [])
    plain = _measure()[4]
    for words in _forms(kind):
        _python(kind, _words(words))
        _check(words, _measure(), plain)
    _python("stdBrick", ["-damp", 7])   # at rest: leaves no damping stress behind for the next stdBrick without damping
    ops.reactions()
    ops.wipe()


@pytest.mark.parametrize("kind", KINDS)
def test_python_refuses_the_rest_with_a_message(kind, capfd):
    for words, named in _wrong(kind).items():
        capfd.readouterr()
        with pytest.raises(Exception):
            _python(kind, _words(words))
        said = "".join(capfd.readouterr())
        assert f"element {kind} 1:" in said and named in said, (words, said)
        assert ops.getEleTags() in (None, [], ()), words
    ops.wipe()


@pytest.mark.parametrize("kind", KINDS)
def test_python_keeps_one_or_two_body_forces(kind):
    """It has always read them right after the material tag, with zero for the rest. An option may follow now."""
    for words, want in (([0.8], [-0.1, 0.0, 0.0]), ([0.8, 1.6], [-0.1, -0.2, 0.0]),
                        ([0.8, 1.6, "-lumped"], [-0.1, -0.2, 0.0])):
        _python(kind, words)
        got = _measure()
        assert got[1:4] == pytest.approx(want, rel=1e-9, abs=1e-15)
        assert got[0] == pytest.approx(0.25 if "-lumped" in words else 2.0 / 27.0, rel=1e-9)
    ops.wipe()


# -- classic Tcl ---------------------------------------------------------------------------------------------------------

TCL = """
proc probe {kind words} {
  wipe
  model basic -ndm 3 -ndf 3
  nDMaterial ElasticIsotropic 1 1000. 0.3 2.
  damping SecStif 7 %s
  set n 0
  foreach x {%s} { eval node [incr n] $x; fix $n [expr {$n > 1}] 1 1 }
  puts stderr "FORM $kind $words"
  if {[catch {eval element $kind 1 1 2 3 4 5 6 7 8 1 $words} said]} { puts stderr "REFUSED [llength [getEleTags]]"; return }
  if {$said ne ""} { puts stderr "SAID $said" }
  reactions
  set got {}
  foreach d {1 2 3} { lappend got [expr {[nodeReaction 1 $d]}] }
  timeSeries Constant 1
  pattern Plain 1 1 { load 1 1. 0. 0.; eleLoad -ele 1 -type -selfWeight 0. 0. 0. }
  foreach {integrator dt} {{GimmeMCK 1. 0. 0.} 0. {Newmark 0.5 0.25} %s} {
    constraints Plain; numberer Plain; system FullGeneral; test NormUnbalance 1e30 1; algorithm Linear
    eval integrator $integrator; analysis Transient; analyze 1 $dt
    if {$dt == 0.} { lappend got [lindex [printA -ret] 0] }
    wipeAnalysis
  }
  puts stderr "GOT $got [format %%.17g [nodeDisp 1 1]]"
}
""" % (BETA, " ".join("{%d %d %d}" % x for x in CUBE), DT)


def _tcl(tmp_path, kind, lines):
    """{words: what the program wrote for them}"""
    exe = tcl_exe()
    if exe is None:
        pytest.skip("no classic Tcl program (OpenSees) here")
    (tmp_path / "deck.tcl").write_text(
        TCL + "\n".join(f"probe {kind} {{{w}}}" for w in lines) + "\nputs stderr FORM\nexit 0\n", encoding="utf-8")
    done = subprocess.run([exe, "deck.tcl"], cwd=tmp_path, capture_output=True, text=True, timeout=120)
    parts = done.stderr.split(f"FORM {kind}")
    assert done.returncode == 0 and len(parts) == len(lines) + 1, (done.stdout + done.stderr)[-3000:]
    for words, part in zip(lines, parts[1:]):
        assert part.split("\n", 1)[0].strip() == words
    return {words: part.split("\n", 1)[1] for words, part in zip(lines, parts[1:])}


@pytest.mark.parametrize("kind", KINDS)
def test_classic_tcl_reads_every_order(tmp_path, kind):
    plain = None
    for words, said in _tcl(tmp_path, kind, _forms(kind)).items():
        line = [x for x in said.splitlines() if x.startswith("GOT")]
        assert line and "SAID" not in said, (words, said)
        got = [float(x) for x in line[0].split()[1:]]
        stiffness = 1.0 / got[4] - 4.0 * got[3] / DT**2
        plain = stiffness if plain is None else plain
        _check(words, [got[3], *got[:3], stiffness], plain)


@pytest.mark.parametrize("kind", KINDS)
def test_classic_tcl_refuses_the_rest_with_a_message(tmp_path, kind):
    wrong = {**_wrong(kind), **FEW}
    for words, said in _tcl(tmp_path, kind, list(wrong)).items():
        assert "REFUSED 0" in said, (words, said)
        assert f"element {kind} 1:" in said and wrong[words] in said, (words, said)
