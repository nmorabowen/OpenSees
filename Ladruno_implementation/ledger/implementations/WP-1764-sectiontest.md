---
wp: WP-1764
title: "SectionTest and the contract test of layered shell sections"
date: 2027-01-01
pr: "#1780"
status: "shipped"
section: "table"
banner: "SectionTest — one section alone, and the contract test of layered sections (#1764)"
---
| **SectionTest, and the contract test of layered shell sections** (#1764) — a Python command beside `NDTest` that holds a copy of one section, without element, Domain or analysis: strain, force, tangent, initial tangent, commit, revert, mass, recorder, copy, save, restore, parameter, buffers and threads. `tests/test_section_contract.py` asks the same 20 questions in 10 s: `LayeredShell` and `LadrunoShellModifier` with 21 layer laws, `PlateFiber` and `DoublePlateFiber` with the 8 that fill a section of one law, `LayeredMembraneSection` with 9. Threads are run only where the section allows it, which today is `LayeredShell` with 6 of the laws. What is red today is a list by section, question, answer and law, with sizes: a new, a grown and a cured one fail. `size`, `parameter`, `mass` and `recorder` compare with a numpy reference that shares no code with OpenSees, `strength` with the curves of concrete and bars. | command + test | — | `SRC/interpreter/OpenSeesNDTestCommands.cpp`, `tests/test_section_contract.py`, `tests/_testbed/ref_section.py` | ✅ shipped | #1764 |
