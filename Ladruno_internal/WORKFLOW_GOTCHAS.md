---
title: Ladruno PR / CI / git workflow gotchas
project: Ladruno
tags:
  - internal
  - workflow
  - ci
---

# Workflow gotchas — PR, CI, and git on the `ladruno` fork

Hard-won process lessons for working on this fork. None of these are about the
*code* — they are about the **PR/CI/git workflow**, which behaves differently
here than on a normal repo because `ladruno` historically **auto-merged open
PRs very fast** (an automated babysitter merged `guppi/*` worktree branches
within minutes, usually squash, several per hour). That single fact caused
most of the traps below.

> **POLICY (in force since 2026-08-30):**
> [[../Ladruno_implementation/87_ladruno_depth_with_width_adr|ADR-87]] ended
> the auto-merge era. `ladruno` now has branch protection: **Zone-A (Ubuntu)
> and classTag+manifest are required checks, `enforce_admins` is on** — no
> merge lands without them, admin token included. The working shape (D9): one
> branch per work package (`wp/<n>-<slug>`), a **draft PR opened on day one**
> (drafts run the static gates per push; the full Zone-A build fires on
> ready_for_review or `workflow_dispatch`), exactly one deliberate merge
> event when the warrant package is complete, **merge commits for WP PRs**
> (squash only for
> small fixes — squash is why `git branch --merged` undercounts, see D10),
> never `gh pr merge --auto`. Merged head branches auto-delete
> (`delete_branch_on_merge`). The traps below remain real history and still
> bite on stale clones; read them with the new policy in mind.

> These were previously only in an agent's machine-local memory. Ported here so
> the knowledge survives a fresh clone on another machine. See also the global
> `~/.claude/CLAUDE.md` stacked-PR `--base` note and the project `CLAUDE.md`
> ledger rules.

---

## 1. Stranded commits — don't pile increments onto a merged PR branch

**The trap:** you open a PR from a `guppi/*` branch; it auto-merges (often
squash) within minutes. You then push *more* commits to the **same branch**
assuming they'll append to the open PR. They don't — a merged PR is terminal,
pushes neither reopen it nor create a new PR, so those commits sit **stranded**
on an orphaned branch, absent from `ladruno`, while `ladruno` advances without
them.

This has bitten repeatedly (PR #65 LadrunoBrick, #82 LadrunoJ2, #151 EAS, #163
InitDefGrad) — even follow-ups pushed *minutes* after opening race the
auto-merge.

**The tells:**
- `gh pr view <n> --json state,commits` shows `state: MERGED` with `nCommits: 1`
  (squash) while you have more local commits.
- `git branch -r --contains <your-code-sha> | grep ladruno` prints **nothing**.

**Rules:**
- **One logical PR per branch.** For *any* follow-up increment, branch fresh
  from current `ladruno` — never reuse a branch whose PR you already opened.
- Re-checking `state==OPEN` before pushing is **not enough** — it can merge
  between the check and the push. Just always branch fresh.
- After the final push, **prove the code landed**:
  `git branch -r --contains <code-sha> | grep ladruno` must print a line.

**Recovery:** open a NEW PR from the leaf branch → `ladruno`. First
`git merge origin/ladruno` locally to pull current and resolve conflicts in the
shared vanilla files (`SRC/classTags.h`, `FEM_ObjectBrokerAllClasses.cpp`,
`OpenSeesElementCommands.cpp`, the ledgers — the material team edits these too),
rebuild, re-run the battery, then push and PR. Stranded commits cherry-pick
cleanly onto the fresh branch in practice.

**Two fresh-branch hazards that bit during recovery (ladruno advancing mid-session):**
1. `git stash -u` + `stash pop` can sweep in *stale* files from a parallel
   session and silently revert ladruno's newer copies. **Always**
   `git diff --cached origin/ladruno --stat` before committing and confirm the
   staged set is EXACTLY your files.
2. If your branch base is an *ancestor* of current `ladruno`, the diff attributes
   others' work to your PR. Rebase onto `origin/ladruno` tip:
   `git diff HEAD -- <my src> > p.patch; git reset --hard origin/ladruno; git apply p.patch`,
   then redo doc/ledger edits.
3. `git reset --hard` **deletes staged-but-uncommitted new files** (untracked
   survive, but `git add`ed-then-uncommitted do not). Copy new files aside or
   `git stash` them first. (Recovered a lost doc once via
   `git fsck --lost-found` → `git cat-file -p <blob>`.)

---

## 2. "Ledger CI issue" = a stale, conflicting PR (CI never ran)

Because `ladruno` merges several PRs per hour, a feature branch goes stale within
hours and its PR re-conflicts on the shared ledgers.

**Why it looks like a CI problem:** an un-mergeable PR (content conflict vs
current `ladruno`) makes GitHub **refuse to run** the `pull_request` workflow on
the merge ref. `gh pr checks` then shows **"no checks reported"** — which looks
like CI is just slow, but actually means the PR is CONFLICTING and CI is blocked.
That presents to a human as a vague "ledger CI issue."

**Recovery recipe (proven on PR #108):**
1. `git fetch origin ladruno`; check distance with
   `git rev-list --count HEAD..origin/ladruno`.
2. `git merge --no-commit --no-ff origin/ladruno` and resolve:
   - **The ledgers no longer conflict** (WP-161): each entry is its own
     fragment file under `Ladruno_implementation/ledger/`. A branch cut before
     WP-161 that edited a `LEDGER_*.md` converts its edits once with
     `python ci/ledger.py migrate` and takes the stubs
     (`Ladruno_implementation/ledger/README.md`, last section).
   - **`FEM_ObjectBrokerAllClasses.cpp`** conflicts when a sibling added a broker
     include+case next to yours → **keep-both** (additive).
3. **Re-run the gates on the MERGED tree** (`python ci/check_classtags.py` +
   `ci/check_manifest.py`) — CI runs them on the merge, so this is the real check.
4. **Inherited manifest debt** (see §3): backfill any missing rows the gate
   surfaces, not just your own.
5. Commit the merge, push. Verify `gh pr view <n> --json mergeable` → MERGEABLE
   and CI starts. (`mergeable=UNKNOWN` right after a push is just GitHub
   recomputing; `statusCheckRollup` conclusions are authoritative.)
6. Churn can re-bite between fetch and push — just merge again; the second
   conflict is usually tiny.

### 2a. Ledgers are per-WP fragments — the union-merge section is retired (WP-161)

Until WP-161 the three ledgers were single files with `merge=union`. Union takes
**both** sides of every hunk: right for pure appends, silently wrong when one
side edits a row in place (PR #704, 2026-08-05, kept a retracted
LadrunoLoadControl row next to its correction under a "clean" merge). And
GitHub's server-side merge ignores the driver (§9), so every ledger append made
every other open PR read CONFLICTING. Over the 60 PRs before WP-161: 77
merge-ups, 64 conflicted, 55 on the ledgers only.

Now:

- **Write a fragment, never a `LEDGER_*.md`:**
  `Ladruno_implementation/ledger/<kind>/WP-<nnn>-<slug>.md`. The committed
  `LEDGER_*.md` are stubs; `python ci/check_ledger_fragments.py` fails on an
  edited one — which is exactly what a stale branch's union merge produces.
- **A follow-up edits the older WP's fragment** (`status: "fixed-by WP-<nnn>"`
  + a `#### Follow-up (WP-<nnn>)` section). Small file, rare concurrency, and
  a real 3-way merge: an in-place edit now conflicts instead of duplicating.
- **Duplicates are a gate failure** (F3: same body or same quirk heading), not
  something to `grep -c` for after every merge.
- `banner_features.txt` keeps `merge=union` (append-only data); the duplicate
  trap still applies there — a duplicated line prints twice in the banner.
- Never add `merge=union` to code, tests or docs that are edited in place.

NB cross-namespace classTags do NOT collide in `check_classtags` (family = text
before the final `_<Name>`), so e.g. `ELE_TAG_BezierTri6`=33000 and
`MAT_TAG_LadrunoUniaxialJ2`=33000 coexist fine.

---

## 3. CI gates are fast-check-only — `ladruno` HEAD can be broken

**Auto-merge gates ONLY on the classTag+manifest fast check — NOT the Zone-A
(Ubuntu) job (neither the build nor the pytest).** Consequences:

- A PR that **fails to compile** can still merge (PR #175 did). A broken build on
  `ladruno` HEAD then makes EVERY later PR's Zone-A red — and since the build
  dies, the pytest phase never runs, so test bugs stay masked until the build is
  fixed.
- `check_manifest.py` (gate **G9**) is **NON-BLOCKING** — PRs merge red — so a
  classTag shipped without its `manifest.yaml` row leaves `ladruno` HEAD already
  failing G9, and every later PR *inherits* the failure.

**Rules:**
- After pushing C++ to a fork PR, **watch the Zone-A job** and fix-forward. Green
  fast-gate ≠ green build. A fast (~1–2 min) Zone-A fail = compile error; a slow
  (~5–6 min) fail = test failure. If `ladruno` HEAD is broken, your fix unblocks everyone.
- **`gh pr checks <n> --watch` exits PREMATURELY — do not trust its exit 0 as "Zone-A
  passed".** It watches only the check-runs registered *at the moment it polls*. Zone-A
  registers a few seconds after push, so if classTag (fast) has already passed and Zone-B
  is `skipping`, the watch sees "all known checks done" and exits 0 **before Zone-A even
  appears** (observed on #384/#385: watch exited 0, then `gh pr checks` showed Zone-A
  *pending*). For a code PR, confirm the ACTUAL Zone-A run instead:
  `gh pr checks <n>` must list Zone-A with a terminal `pass`, OR watch the run id directly
  — `gh run watch <run-id> -i 180 && gh run view <run-id> --json conclusion` (the default of 3 s
  uses up the account's 5,000 requests per hour, and then every `gh` call fails with HTTP 403). Merging on a
  premature watch-exit risks landing a Linux-only break on `ladruno` HEAD (the C4/D2 merges
  got lucky — Zone-A passed after the fact, but verify, don't assume).
- **Put the `classTags.h` `#define`, the `manifest.yaml` row, AND the ledger row
  in the SAME commit.** Never a follow-up commit — a failing gate is exactly what
  tempts you to "just push the fix" into the auto-merge race (→ §1 stranding).
- When recovering, run `python ci/check_manifest.py` on the fresh branch FIRST —
  it lists ALL missing rows (yours + inherited); backfill them all in one PR.

---

## 4. `gh pr` multi-line body — use `--body-file -`, never `--body @-`

To give `gh pr create`/`gh pr edit` a multi-line body from a heredoc, use
**`--body-file -`** (reads stdin). **NEVER `--body @-`** — that is curl syntax;
`gh` takes `@-` as the LITERAL body string and ignores stdin, so the PR ships
with the 2-char body `@-` and your whole description is silently dropped (no
error). This bit across PRs #175–#181.

```sh
gh pr create --base ladruno --title "..." --body-file - <<'EOF'
...body...
EOF
```
(closing `EOF` at column 0). Sanity-check once:
`gh pr view <n> --json body --jq '.body|length'` — a length of ~2 means it failed.
`gh pr edit <n> --body-file -` backfills an already-created/merged PR.

---

## 5. Mandatory: stamp the LADRUNO header on every new authored file

Every **new fork-authored** class/source file (any element / material /
integrator / recorder / utility we author — the `LEDGER_implementations.md` set)
MUST carry the stamped LADRUNO header (ASCII art + the four-author credit
"Nicolas Mora Bowen · Patricio Palacios · José Abell · Guppi"). This is
**non-optional**, part of "done" for the implementation, not a later cleanup
(standing user instruction).

**How:** add the new file's path/glob to the `GLOBS` list in
`Ladruno_scripts/stamp_headers.py`, then run `python Ladruno_scripts/stamp_headers.py`
(idempotent; inserts the block below the OpenSees/PEER header). `--check` exits 1
if any authored file is unstamped — good as a pre-commit / CI gate. Do **not**
stamp vanilla upstream files (→ §6); those keep their original header + inline
`// Ladruno` markers.

**Why it matters beyond credit: the stamp is the quirk lint's scope.**
`ci/check_quirk_patterns.py` scans only files carrying `LADRUNO-HEADER-START`, so an
unstamped fork file is invisible to L1/L2/L4. It happened twice: LadrunoDispBeamColumn
(WP-116), then 31 files / 8,042 lines at once (WP-120 R1, fixed by WP-122), among them
shared seams (`LadrunoMassCache.h`, `LadrunoResponseTokens.h`, `CriticalTimeStep`,
`LadrunoHHT`/`LadrunoGeneralizedAlpha`). Two traps behind it. Nothing in CI ran
`--check` — since WP-122 the `static-gates` job does ("header stamp covers GLOBS").
And `--check` only saw files already in GLOBS, so a file never added to GLOBS stayed
unstamped with a green check. Since WP-122 `--check` also fails on any tracked `SRC`
source that upstream OpenSees does not have and that is missing from GLOBS, whatever its
name. "Upstream has it" is read from the committed `Ladruno_scripts/upstream_src_manifest.txt`,
so CI needs no network. (A separate Ladruno-in-the-path rule stays as a
manifest-independent backstop.) Consequences:
- **New fork file → add it to GLOBS and stamp**, or CI goes red naming it.
- **After merging `OpenSees/OpenSees` into `ladruno`**, upstream's new files are not in
  the manifest yet and CI names them as "fork sources not in GLOBS". Do **not** add them
  to GLOBS — refresh the manifest (needs the `upstream` remote):
  `git fetch upstream master && python Ladruno_scripts/stamp_headers.py --refresh-upstream-manifest`.
- A fork-added file that must not be stamped (vendored third-party code) goes in
  `NOT_STAMPED` in `stamp_headers.py` with a reason; an exemption that no longer
  exempts anything fails `--check`.
- **Deleting or renaming a fork file → remove or fix its GLOBS entry.** `--check` fails on
  an entry that matches no file (WP-122 found 5, left behind when #419 deleted the
  `ExplicitBathe*` family). Globs are case-sensitive on the Linux runner, so an entry with
  the wrong case is dead in CI even though Windows matches it.

---

## 6. Vanilla-file footprint — keep it minimal and additive

Different change budgets by surface, all in service of long-term upstreamability:

- **Frozen `MPCORecorder.cpp` (MPCO):** only touch what pertains to *our own
  elements*. Deliberately frozen (byte-identical to upstream). Do not add features
  or refactor it.
- **Ladruno recorder (`MPCORecorderLadruno.cpp` + `MPCOL_*`):** ours — change freely.
- **Vanilla OpenSees files** (element/material/transf/etc.): keep edits to the
  **minimum needed**, strictly additive, never alter existing behavior. Mark every
  touch with a `// Ladruno` comment and add a `LEDGER_vanilla_files.md` row (so the
  set is reconstructable via `grep -rn "Ladruno" SRC/`).
- **EXCEPTION — genuine upstream bugs:** if something in vanilla OpenSees is an
  actual error (not just inconvenient), surface it, **ask, and fix only with the
  user's approval** — then still mark `// Ladruno` + ledger it. Real bugfixes are
  the most upstreamable kind of change; the minimal-footprint rule is about not
  bolting fork-only *features* into vanilla files, not leaving known bugs in place.

**Litmus test before editing a vanilla `SRC/` file:** "is this the smallest
additive hook that makes our feature work?" If a change belongs in our own code,
put it there, not in the vanilla file.

### 6a. `.gitattributes` marks ~5,300 files `-text`, so line-ending churn inflates the recorded footprint ~170x

**Root cause, and it is not anybody's editor being wrong.** The root
`.gitattributes` opens with `* text=auto !eol` and then spends **5,323 of its
5,345 lines** listing individual files as `-text` — a CVS/SVN→git conversion
artifact inherited from upstream. `-text` tells git to store bytes **verbatim**
and normalize nothing, so those files have **no canonical line ending**: whatever
the last committer's editor emitted is what git keeps. Any contributor whose
editor disagrees rewrites the whole file, and the §6 footprint audit then reads a
routine registration hook as a core rewrite.

Measured case: PR #700 records **10,543** changed lines across
`SRC/interpreter/OpenSeesCommands.{cpp,h}`; the real change is **63 lines**. The
parent blob was ordinary CRLF (5,240 LF / 5,240 CR), the child is pure LF
(5,303 LF / 0 CR) — a plain CRLF→LF flip, stored verbatim because `-text` was in
force on both files.

- **Detect:** `diff --strip-trailing-cr <(git show REV^:path) <(git show REV:path)`.
  Tiny result + huge `git show --numstat` = ending churn. To see it directly,
  `git cat-file blob $(git rev-parse REV:path) | tr -cd '\r' | wc -c` — and use
  `git ls-files --eol` for the index-vs-worktree view across many files.
  Beware `grep -c $'\r$'` inside nested command substitution: if the `$'...'`
  quoting doesn't survive, the pattern degenerates and matches *every* line, which
  reads exactly like "all lines are CRLF". If a CR count equals the total line
  count on both sides of a comparison, suspect the measurement, not the file.
- **Audit with it:** any footprint review, upstream-port sizing, or
  `LEDGER_vanilla_files` row for a big-numstat interpreter file must quote the
  strip-trailing-cr count, not the raw numstat, or the fork looks far more
  divergent from upstream than it is.
- **Fixed for the registration surface (PR #706).** The eight files every fork
  feature touches to register a class — `OpenSeesCommands.{cpp,h}`,
  `{Python,Tcl}Wrapper.cpp`, `OpenSees{Element,Pattern}Commands.cpp`,
  `tcl/commands.cpp`, `classTags.h` — now carry an explicit `text` override at the
  END of `.gitattributes` (last matching line wins). All eight were already LF in
  the blob, so it was a **zero-diff** change that simply makes it permanent.
  Verified A/B: CRLF-ify a covered file and `git add` it → **empty** staged diff;
  do the same to a still-`-text` file (`OpenSeesCommandsTcl.cpp`) → **188/188**
  whole-file churn.
- **Still exposed:** every other `-text` file. If you find yourself fighting
  ending churn on one, add it to that block rather than re-normalizing by hand —
  but check `git ls-files --eol` first: adding `text` to a file whose blob is
  CRLF *does* produce a one-time whole-file diff, and for a vanilla file that
  becomes permanent divergence from upstream. Zero-diff only holds for blobs that
  are already `i/lf`. A repo-wide `git add --renormalize .` would rewrite ~447
  blobs and is **not** a casual cleanup on a fork that tracks upstream.

## `gh pr merge --auto` on this repo merges IMMEDIATELY (auto-merge is disabled), and ledger-placeholder fills race the squash

Repo settings have GitHub auto-merge DISABLED (`enablePullRequestAutoMerge`
errors). When you run `gh pr merge --auto --squash` on a PR whose base checks
are already satisfiable, gh falls back to a DIRECT merge — the PR lands
instantly, **without waiting for Zone-A**. Two consequences (both bit us on
2026-07-22, PRs #595/#598):

1. **Do not rely on `--auto` as a CI gate.** If Zone-A must pass first, watch
   the checks yourself and merge after.
2. **The ledger-placeholder race:** the "open PR → get number → fill the
   `| ADR-xx PR |` placeholder → push" flow loses when the PR merges on step 1.
   The fill commit lands on a branch whose base predates the squash ⇒ its own
   PR conflicts. Recovery: fresh branch off updated `ladruno`, redo the
   one-line fill (sed), separate docs PR (#600 pattern). Better: write the row
   with the placeholder, merge, then fill in the NEXT unit's PR.

Also: GNU `sed -i` on a CRLF `SRC/` file rewrites EVERY line ending — a
one-word edit became a 9,900-line diff (OpenSeesCommands.cpp). Use the
byte-preserving Edit path for CRLF sources; check `git diff --stat` before
committing after any sed.

**This bites from BOTH directions, and the warning above did not stop it.**
Hit again 2026-07-26 (ADR-77 C0-5), inverted: a Python patch script doing
`Path(p).write_text("\n".join(lines))` on **LF** sources rewrote every line as
**CRLF**, because `write_text` defaults to `newline=None` -> `os.linesep`. Five
inserted profiler scopes became **1119 changed lines** in `BFGS.cpp` (~1000 more
in `Broyden.cpp`/`KrylovNewton.cpp`).

Why LF sources are the norm here at all: **`.gitattributes` marks most vanilla
`SRC/` files `-text`** (253 KB of such entries), so git does *no* EOL
normalisation in either direction -- whatever byte the tool writes is a real
content change. **The repo's own config, not git's defaults, decides what counts
as a change.**

The cost is not cosmetic on this fork: it defeats `LEDGER_vanilla_files.md`'s
entire purpose (keep the divergence from upstream small and *greppable*) and
makes the PR unreviewable.

- **Avoid:** patch existing sources through bytes, not text --
  `p.write_bytes(p.read_bytes().decode().replace(...).encode())`, or pass
  `newline=""` to `open`. The Edit tool is already byte-preserving; prefer it.
- **Detect:** `git show --stat HEAD` immediately after committing. If a file's
  changed-line count is near its total length, this is why. *Do this even when
  the edit "obviously" touched five lines* -- that assumption is exactly what
  suppressed the check both times.
- **Repair:** `p.write_bytes(p.read_bytes().replace(b"\r\n", b"\n"))` (or the
  reverse) then `git commit --amend`, which is safe while the PR is unmerged --
  confirm with `gh pr view <n> --json state,mergedAt` before force-pushing.

**Related trap, same family (hit 2026-07-27, ADR-77 G2 ext):** the Bash tool's
heredoc layer EATS ONE LEVEL OF BACKSLASH even with a quoted delimiter, so an
inline python script whose anchor contains the two characters backslash-n
receives a real newline instead -- the anchor silently never matches (or worse,
matches wrongly). Write patch scripts to a file (Write tool is verbatim) and
construct backslashes with `chr(92)`.

## 7. The G1 Tcl gate has been green on a DEAD suite — "OK (0 checks passed)"

Found 2026-07-26 by the first marker-gated Tcl step (the ADR-76 LAPACK
regression, #643). The Zone-A `build/Release/OpenSees` binary aborts Tcl
initialization on the CI runner — `application-specific initialization failed:
Can't find a usable init.tcl` — because `TCL_LIBRARY` is not set and the conan
Tcl runtime is not on the binary's search list. After that failure NO OpenSees
command is registered (`invalid command name "wipe"`), so every deck dies on
its first command.

The "Tcl verification suite + ladruno tcl (gated, G1)" step has been hitting
this on EVERY run — visible as two `init.tcl` complaints in even fully green
logs (e.g. run 30173461993) — and still passing, because `runVerificationSuite`
leaves an empty `results.out` and `ci/check_tcl_results.py` reports
`OK (0 checks passed)`. A gate that counts failures must also refuse an empty
result set; "no failures because nothing ran" is the silent-truncation trap.

- **Honest pattern** (the LAPACK step): `export TCL_LIBRARY="$(dirname "$(find
  ~/.conan2 -name init.tcl -path '*/tcl8.6/*' | head -1)")"` before invoking the
  binary, and gate on a positive terminal marker, never the exit code.
- **RESURRECTED (#653, 2026-07-26, stacked on #643):** the G1 step got the same
  `TCL_LIBRARY` export and `check_tcl_results.py` now fails on `total == 0`
  (either fix alone is insufficient — without the export the suite dies empty;
  without the zero-check the death is invisible). First genuine execution:
  **`OK (19 checks passed)`** — all nine verification decks + the ladruno
  cantilever clean, including under the ADR-76 LAPACK singular fix. The gate is
  live; a future `0 checks ran` failure means the Tcl runtime went missing
  again, not that the decks regressed.

---

## 8. Push-then-`gh pr ready` inside one minute SKIPS Zone-A, and the PR still reads mergeable

**The trap.** `ladruno.yml` has `concurrency: {group: <workflow>-<ref>,
cancel-in-progress: true}`. Pushing to a draft and flipping it to ready within
the same minute fires two runs on the same ref: `synchronize` (evaluated while
`draft == true`, so Zone-A is **skipped** by design) and `ready_for_review`
(which would run Zone-A). Cancel-in-progress keeps only one; measured 2026-09-05
on #784 it kept the **`synchronize`** run and cancelled the `ready_for_review`
one. Result: static gates green, `Zone-A (Ubuntu) = skipped`, and GitHub's
branch protection treats a *skipped* required job as satisfied —
`mergeStateStatus: CLEAN` with no build ever having run on that head.

**The tell.** `gh pr checks <n>` shows `Zone-A (Ubuntu)  skipping` on a
non-draft PR, and `gh run list --branch <branch>` shows two runs with the same
`createdAt` second, one `cancelled`.

**Rule.** After `gh pr ready`, confirm Zone-A is `pending`, not `skipping`. If
it skipped, push a real commit (any `synchronize` on a non-draft runs Zone-A)
or `gh workflow run ladruno.yml --ref <branch>`. Never merge on a skipped
Zone-A — the ADR-87 warrant is a *run*, not a green badge.

**The same trap when a job is split (WP-1806).** A required check that is a last
job behind `needs:` of the parts has no check run until the parts end. Until
then the *skipped* one of the draft run stands for it, so for 20 minutes after
`gh pr ready` the PR reads mergeable. And if a part fails, a plain `needs:`
skips the last job, which counts as passed for good. So `Zone-A (Ubuntu)` runs
part 1 itself, is there from the start, and waits for the other parts as its last
step (`ci/zone_a_parts.py wait`). A run that ends as `cancelled` at the time
limit says nothing about the change: start it again.

---

## 9. GitHub's server-side merge IGNORES `merge=union`, so a locally-clean branch can read CONFLICTING — and then no workflow runs at all

> **For the ledgers this is history (WP-161):** they are per-WP fragment
> files now, so two PRs no longer write the same ledger file and this trap no
> longer fires on them. It still applies to any file two branches append to —
> `banner_features.txt` is the one left with `merge=union`.

**The trap.** `.gitattributes` gave the three ledgers and
`banner_features.txt` the `union` merge driver, precisely so two feature
branches that each append a row never collide. That driver lives in the
**working tree's** merge machinery: `git merge` honours it, and so does every
local rebase. GitHub's server-side mergeability probe does **not** run it —
it performs a plain three-way merge — so two branches that each appended a
ledger row are `CONFLICTING` to GitHub while `git merge origin/ladruno` on your
box completes clean with no conflict markers anywhere.

**What that costs you is not the label, it is the CI.** A pull request GitHub
believes is conflicting has no merge commit to test, so the `pull_request`
event's workflow never starts. `gh pr checks <n>` then answers

```
no checks reported on the '<branch>' branch
```

which reads exactly like "CI is broken" or "the workflow file is wrong" — and
both of those are wrong diagnoses. `gh pr view <n> --json mergeable,mergeStateStatus`
is the discriminator: `CONFLICTING` / `DIRTY`.

**Remedy.** Merge `ladruno` into the branch **locally** (where the union driver
runs), commit, push:

```
git fetch origin
git merge origin/ladruno        # union driver applies; ledgers concatenate
git push
```

The branch is then a superset of `ladruno`, GitHub's own merge is trivial, and
the push's `synchronize` event starts the run.

**Two follow-on rules.**

- **Do not push again while that run is in progress.** §8's
  `cancel-in-progress: true` means the second push cancels the first run, and a
  cancelled required check is not a green one.
- **Before WP-161 this hit EVERY open PR each time a sibling merged**, because
  every work package appended to the same three ledger files. The fragments
  remove that shared anchor; if it still happens, look for another file every
  WP appends to and give it the same treatment.

Measured on **#783, 2026-09-05**: the branch merged cleanly locally, read
`CONFLICTING` on GitHub, `gh pr checks` reported no checks at all, and a local
merge of `origin/ladruno` followed by one push produced both a clean merge state
and a running workflow.

## 10. Debugging on the runner: `workflow_dispatch` is not registered until pushed, and `gh run view --log` refuses while the run is in progress (WP-109)

- **Bites (1):** `gh workflow run <file>.yml --ref <branch>` on a brand-new workflow
  file answers `HTTP 404: workflow … not found on the default branch`. GitHub only
  registers a workflow after it has run once from a push. Give the debug workflow a
  `push:` trigger scoped to the WP branch (and to the paths whose change should
  re-run it) — the first push registers it, every later push re-runs it, and
  `workflow_dispatch` works from then on.
- **Bites (2):** `gh run view <run> --log` (and `--job <id> --log`) print *"run … is
  still in progress; logs will be available when it is complete"* even for a job
  that finished 20 minutes ago, if a sibling job is still running. The REST endpoint
  does not care: `gh api --allow-escape-sequences
  repos/nmorabowen/OpenSees/actions/jobs/<job-id>/logs > job.log` (job ids from
  `gh run view <run> --json jobs`). Without `--allow-escape-sequences` gh refuses the
  ANSI-coloured body outright. Strip colours with `sed 's/\x1b\[[0-9;]*m//g'`.
- **Why it matters here:** the WP-109 segfault reproduced ONLY on ubuntu-latest
  (gcc 13 / 24.04), not on esmeralda (gcc 11 / 22.04), so the runner was the
  debugger: a dispatch-only workflow built with `-g`, installed gdb, ran the suite
  under `gdb -batch -ex run -ex bt`, and the backtrace named the root cause
  (BUILD_GOTCHAS §16). Delete such a workflow at closeout — a dead one in
  `.github/workflows/` is clutter that a future agent will wonder about.

---

## 11. A classic Tcl test looks for `OpenSees` in `dist/bin`, and Zone-A has it in `build/Release` (#1653)

- **Bites:** the test skips, the job is green, and nobody sees it. On 2026-12-28 Zone-A skipped 300 cases in 53
  files this way, on a run that had built the program. `pytest -v` cuts the reason of a skip to a few letters
  (`SKIPPED (clas...)`), so the log does not show it either; `-rs` prints the reasons in full.
- **Fix:** the pytest step sets `LADRUNO_TCL_EXE` to `build/Release/OpenSees`, and `build.sh test` does the same.
  A new test takes the path from `tests/_tcl_exe.py` (`tcl_exe()`), never from a path of its own. Setting the
  variable to a file that is not there turns the classic Tcl tests off.
- **Guard:** `tests/conftest.py` turns a skip into a failure when its reason names `OpenSees` and `tcl_exe()` finds
  the program. It reads the reason, so write one that names `OpenSees` (`classic OpenSees exe not found`). It cannot
  see `if exe.exists():` around a block of a test: that passes without running, so call `pytest.skip` instead, or put
  the Tcl part in a test of its own.
- **The same for the Python engine (#1675):** 26 files looked for `dist/bin/opensees.pyd`, its Windows name, and were
  skipped whole on Linux; others skipped single cases. A test takes the folder from `tests/_engine.py`
  (`engine_dir()`, and `bind_worktree_engine()` to import from it), also for a child process. It looks at
  `LADRUNO_DIST_BIN` and `LADRUNO_BIN`, then in `dist/bin`, `tests/` and `build/Release`. The guard fails a case, or a
  whole file skipped at import, whose reason says that the engine is missing or not
  importable while `engine_dir()` finds it.
- **A file that no job runs rots:** of these, `test_wp133`, `test_wp135` and `test_ladruno_up_hypo_pdmy` had been
  failing unseen on a PC with AVX2 (quirk `WP-1675-pdmy-quad-decks-amplify-round-off.md`). In a skip, a true reason
  counts too: `test_wp305` said "has no `system UmfPack`" when it had not found the engine.
