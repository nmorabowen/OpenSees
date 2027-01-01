"""Self-test for quirk-lint rule `argument-order` (#1572) in ci/check_quirk_patterns.py.

Run: pytest -q ci/test_quirk_argument_order.py
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _quirk_testkit as kit  # noqa: E402
import check_quirk_patterns as cq  # noqa: E402


def _file(tmp_path, text):
    root = kit.tree(tmp_path, {"SRC/element/Shell.h": text})
    return cq.check_argument_order(root, kit.rel(root))


def _run(tmp_path, statement):
    return _file(tmp_path, "void Shell::restoreInternalData(const Vector& v, int pos)\n{\n    " + statement + "\n}\n")


@pytest.mark.parametrize("statement", [
    "x = Vector3Type(v(pos++), v(pos++), v(pos++));",                        # the incident
    "auto lamv = [&v, &pos](Vector3Type& x) {\n x = Vector3Type(v(pos++),\n v(pos++), v(pos++));\n };",
    "x = Vector3<double>(v(++pos), v(++pos), v(++pos));",
    "node->setTrialDisp(v(pos--), v(pos--));",
    "set(v(pos += 1), v(pos += 1));",
    "m[i](pos++, pos++);",
    "(*m)(pos++, pos++);",
    "(fn)(v(pos++), v(pos++));",                                             # no cast, a call
    "(ns::fn)(v(pos++), v(pos++));",
    "foo(v(pos++), Pair{1, 2}, v(pos++));",
])
def test_flags_a_counter_stepped_in_several_arguments(tmp_path, statement):
    out = _run(tmp_path, statement)
    line = 3 + statement.count("\n", 0, statement.index("Vector3Type(v") if "lamv" in statement else 0)
    assert len(out) == 1 and "`pos`" in out[0] and f"Shell.h:{line}:" in out[0], out


@pytest.mark.parametrize("text", [
    "Shell::Shell(const Vector& v, int pos)\n : x(v(pos++), v(pos++)), n(0)\n{\n}\n",        # an initializer list
    "struct Shell {\n  Shell(const Vector& v, int pos) : x(v(pos++), v(pos++)) {}\n};\n",
    "static int pos = 0;\nstatic Pair both(next(pos++), next(pos++));\n",
    "struct S {\n  void operator()(int& pos) { set(pos++, pos++); }\n};\n",
    "auto f(int& pos) -> int\n{ return set(pos++, pos++); }\n",
])
def test_flags_it_outside_a_plain_function_body(tmp_path, text):
    out = _file(tmp_path, text)
    assert len(out) == 1 and "Shell.h:2:" in out[0], out


@pytest.mark.parametrize("name, statement", [
    ("(*pos)", "set(v((*pos)++), v((*pos)++));"),
    ("n[0]", "set(v(n[0]++), v(n[0]++));"),
    ("data.pos", "set(v(data.pos++), v(data.pos++));"),
    ("(*pos)", "set(v(++*pos), v(++*pos));"),
    ("(*pos)", "set(v(++*pos), v((*pos)++));"),
    ("pos", "set(v((pos)++), v((pos)++));"),
    ("a[b[0]]", "set(a[b[0]]++, a[b[0]]++);"),
])
def test_flags_counters_that_are_not_plain_names(tmp_path, name, statement):
    out = _run(tmp_path, statement)
    assert len(out) == 1 and f"`{name}`" in out[0], out


@pytest.mark.parametrize("statement", [
    "x = Vector3Type(v(pos), v(pos + 1), v(pos + 2)); pos += 3;",            # the repair
    "int tag = (int)v(pos++), ms = (int)v(pos++), ss = (int)v(pos++);",      # declarators are in order
    "for (int i = 0, j = 0; i < 3; i++, j++) { a(i) = b(j); }",
    "set(v(pos++), w(other++));",                                            # two counters
    "set(a.n++, b.n++);",
    "Foo a(v(pos++)), b(v(pos++));",
    "for (int i = 0; i < 3; pos++, pos++) { }",
    "data(pos++) = x.w(); data(pos++) = x.x();",
    "// x = Vector3Type(v(pos++), v(pos++), v(pos++));",
    "foo({v(pos++), v(pos++)});",                                            # a list in braces is in order
    "set(Vector3Type{v(pos++), v(pos++), v(pos++)});",
    "(void)(v(pos++), v(pos++));",                                           # the comma operator
    "static_cast<void>(v(pos++), v(pos++));",
    "if (more) (v(pos++), v(pos++));",
    "while (more(1)) (v(pos++), v(pos++));",
    "using T = decltype(pos++, pos++);",
    "bool b = noexcept(pos++, pos++);",
    "(unsigned int)(v(pos++), v(pos++));",
    "(long long)(v(pos++), v(pos++));",
    "(std::size_t)(v(pos++), v(pos++));",
    "(const Real *)(v(pos++), v(pos++));",
    "set(a(0).pos++, a(1).pos++);",                                          # two objects
    "set(get(0)->pos++, get(1)->pos++);",
    "set(++v(0), ++v(1));",                                                  # what v(0) returns is stepped
    "set(++a(0).pos, ++a(1).pos);",
    "set(++get(0)->pos, ++get(1)->pos);",
    "set(a(0)++, b(0)++);",
    "set(a(i)++, b(i)++);",
    "loop(n, [&](int i) { int a[3] = {0, 0, 0}, b[3] = {0, 0, 0}; for (int d = 0; d < 3; d++) a[d] = i;"
    " for (int d = 0; d < 3; d++) b[d] = i; });",
    "both([&]() { n++; }, [&]() { n++; });",
    "run(std::move([&]{ n++; }), wrap([&](int i) mutable -> int { return n++; }));",
])
def test_passes_what_is_in_order(tmp_path, statement):
    assert _run(tmp_path, statement) == []


@pytest.mark.parametrize("statement", [
    'foo("{", v(pos++), "}", v(pos++));',
    'foo("//", v(pos++), v(pos++));',
    'say("/*"); x = Pair(v(pos++), v(pos++)); /* end */',
    "foo(v(pos++), ';', v(pos++));",
    "foo('{', v(pos++), '}', v(pos++));",
    """foo('"', v(pos++), '"', v(pos++));""",
    r"foo('\'', v(pos++), '\\', v(pos++));",
])
def test_text_in_quotes_hides_nothing(tmp_path, statement):
    assert len(_run(tmp_path, statement)) == 1


def test_a_file_is_not_judged_by_another_statement_in_it(tmp_path):
    """The lambdas of three MPM headers were flagged as soon as any line of the file stepped a counter twice."""
    text = ("int x = v(p++), y = v(p++);\nloop(n, [&](int i) { int a[3] = {0, 0}, b[2] = {0, 0}; for (int d = 0; d < 2; d++) a[d] = i;"
            " for (int d = 0; d < 2; d++) b[d] = i; });")
    assert _run(tmp_path, text) == []
    assert _run(tmp_path, "int x = v(q++), y = v(q++); run(std::move([&]{ pos++; }), std::move([&]{ pos++; }));") == []
