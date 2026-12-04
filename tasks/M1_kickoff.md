# tasks/M1_kickoff.md: Milestone M1 task brief and acceptance checklist

This is a task brief, not a specification. `CLAUDE.md` is the specification and wins on any conflict. Do not copy rules from `CLAUDE.md` into this file.

Milestone M1 = parser, semantic and unit pass, linter, provenance sidecar, and a CLI with `check`, `lint` and `provenance`. No simulation engine. No emitters (those are M2 and M3).

The kickoff prompt for the builder lives in `START_HERE.md`. This file holds the acceptance checklist the owner uses to judge the result.

---

## M1 acceptance checklist

You can check most of this by running commands, without reading code. Paste the outputs back to Claude chat for review.

### A. Install (clean Windows 10/11 virtual environment)
- [ ] `pip install -e ".[dev]"` finishes with no compiler error and no WSL.
- [ ] `mdsl --help` lists `check`, `lint`, `compile`, `run`, `provenance`.
- [ ] `mdsl compile examples/reference.mdsl` prints "not implemented in M1" and exits non-zero.

### B. Parser
- [ ] `mdsl check examples/reference.mdsl` exits 0.
- [ ] The reference file parses under LALR and under Earley with 0 ambiguity nodes.
- [ ] A file with a syntax error reports `file:line:col` and a readable message, not a Python traceback.
- [ ] `PRODUCE()` with no arguments is rejected by the semantic pass with a clear error naming the missing arguments.
- [ ] `BLOCK_AVG 2.5` is rejected.

### C. Units
- [ ] `dist_cutoff=0.35` (no unit) fails with `MissingUnitError` and a line:col.
- [ ] `dist_cutoff=50 ps` fails with a dimension error that names both dimensions.
- [ ] `0.35 nm` and `3.5 A` are treated as the same distance (a test shows it).
- [ ] The Hypothesis test for `A` versus identifier `A` and for signed quantities passes.

### D. Linter
- [ ] `mdsl lint --list-rules` shows every rule PL-001 to PL-014 as implemented or deferred, with a reason for each deferred one.
- [ ] Each implemented rule has one triggering test and one clean test.
- [ ] A hydrogen-bond cutoff of `0.45 nm` triggers PL-006 as an ERROR with rationale and fix.
- [ ] `PRODUCE` without `MINIMIZE` triggers PL-001.
- [ ] A bare PDB ligand triggers PL-013.
- [ ] `examples/reference.mdsl` produces no ERROR (warnings are acceptable; list them).

### E. Provenance
- [ ] `mdsl provenance examples/reference.mdsl` writes a `*.provenance.json`.
- [ ] The SHA-256 in the file matches an independent hash of the source (`Get-FileHash` on Windows).
- [ ] The file has no credential fields.

### F. Quality gates
- [ ] `pytest` passes, and coverage on the M1 modules is reported. (The 90% target is a project goal; report the actual figure, do not round it.)
- [ ] `ruff` and `mypy` pass.
- [ ] `.github/workflows/ci.yml` exists and targets `windows-latest` and `ubuntu-latest`. **Passing CI on a real GitHub run is not proven until you see the green run.**

### G. Process
- [ ] `docs/argument_schema.md` was approved by the owner before Step 1 started.
- [ ] No file in `src/` exists for M2 or M3.
- [ ] CLAUDE.md Section 9.2 and Section 10 were updated, and any open questions from the builder are listed.
- [ ] Antigravity stopped after M1.

### What this checklist cannot show
It shows the code behaves as specified. It does not show the physics is right. Rule thresholds (PL-005, PL-009) are still `[VERIFY]`, and no parity benchmark exists until M4.
