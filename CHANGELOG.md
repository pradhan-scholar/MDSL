# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Fixed
- Added explicit `pint.UnitRegistry` type annotation on `ureg` in `src/mdsl/semantics.py` to fix `mypy` `[var-annotated]` failure on Python 3.11.

## [0.2.3-alpha] - 2026-11-28

### Changed
- **Parser & Input Handling (`src/mdsl/parser.py`, `src/mdsl/cli.py`)**:
  - Added BOM-tolerant UTF-8 reading and LF/CRLF normalization (`read_source_file`).
  - Non-UTF-8 files (e.g. UTF-16) raise a one-line `MDSLEncodingError` instead of a traceback.
  - Syntax errors at end-of-file report `"unexpected end of file"`.
- **Semantic Analysis (`src/mdsl/semantics.py`)**:
  - Enforced one `SYSTEM` block per file (`MultipleSystemsError`).
  - Deferred `COMPARE` in the semantic pass (`"COMPARE is not supported in M1"`).
  - Enforced definition-before-use and symbol-kind validation (`WrongSymbolKindError`) for `COMPUTE` symbol arguments, `HIGHLIGHT` (`SELECT`), and `SHOW_HBONDS` (`hbond_occupancy` `COMPUTE`).
  - Added physical-sanity checks (`InvalidValueError` with `line:col`) on `duration`, `timestep`, `save_every`, `checkpoint_every`, `cutoff`, `padding`, `dist_cutoff`, `pressure`, `temperature`, `concentration`, and `angle_cutoff`.
  - Aggregated all missing required arguments into one message with exact stage/call `line:col`.
- **Pre-Flight Linter (`src/mdsl/linter.py`)**:
  - Deferred `PL-008` and `PL-010` with documented reasons in `mdsl lint --list-rules`; removed heuristic implementations and tests.
  - Restricted `PL-009` to check only the frame count implied by `WINDOW` and `STRIDE`.
  - Changed unevaluated `PL-003` severity to `WARNING` and removed `INFO` severity.
  - Updated `PL-013` and `--require-files` diagnostics to point to the offending property line.
- **Provenance Sidecar (`src/mdsl/provenance.py`)**:
  - Recorded `source.path` as a relative path (or filename), never an absolute path.
  - Recorded `lark`, `pint`, `typer`, and `rich` versions.
  - Recorded resolved values with uniform `"source"` (`"explicit"` or `"default"`) for stages, `PREPARE`, `COMPUTE`, `WINDOW`, and `EXPORT`, and recorded temperatures in kelvin.
- **Housekeeping**:
  - Added `.gitignore`, added Python `3.13` to `.github/workflows/ci.yml`, updated `README.md` to M1 scope, and removed `examples/reference.provenance.json`.

## [0.2.2-alpha] - 2026-11-24

### Added
- **Lark Grammar (`src/mdsl/grammar.lark`)**: Formal EBNF grammar specification with dual parser support:
  - Contextual LALR lexer for production execution.
  - Earley parser with explicit ambiguity mode (0 ambiguity nodes on reference protocol).
- **Parser (`src/mdsl/parser.py`)**:
  - `MDSLSyntaxError` with precise source locations (`file:line:col`).
  - Unit token `A` (ångström) vs identifier `A` resolution.
  - Signed quantities parsing (`-1.5 kcal/mol`).
- **Semantics & Dimensional Units (`src/mdsl/semantics.py`)**:
  - Pint unit registry integration with custom domain definitions.
  - Strict ångström enforcement (`1 A == 1e-10 m`, never ampere).
  - Immediate `degC` to `K` conversion to prevent offset unit calculation errors.
  - Strict argument schema allowlists for stages (`MINIMIZE`, `EQUILIBRATE NVT/NPT`, `PRODUCE`) and functions (`protonate`, `parametrize_ligand`, `solvate`, `add_ions`, `rmsd`, `rmsf`, `rg`, `sasa`, `hbond_occupancy`, `contact_persistence`, `mmgbsa`).
  - Unified symbol table for `SELECT` and `COMPUTE` with duplicate and undefined symbol checking.
  - System-wide stage parameter propagation (`cutoff`, `constraints`, `hmr`).
  - Levenshtein "did you mean" suggestions for unknown stages, functions, and arguments.
- **Pre-Flight Physics Linter (`src/mdsl/linter.py`)**:
  - Implemented rules: PL-001 (stage ordering), PL-002 (timestep stability), PL-003 (frame indexing), PL-004 (equilibration transient), PL-005 (nonbonded cutoff), PL-006 (H-bond geometry), PL-007 (autocorrelation & window duration), PL-008 (visualization label overhead), PL-009 (MM-GBSA sample count), PL-010 (MM-GBSA relative ranking scope), PL-012 (unit tokens in selection strings), PL-013 (ligand PDB bond orders).
  - Deferred rules: PL-011 (OpenFF charge model validation; deferred to M2), PL-014 (Kaggle session limits; deferred to M3).
  - Diagnostic formatting with rule ID, severity, line:col, rationale, and suggested fix.
  - `--require-files` validation mode.
- **Provenance Sidecar Generator (`src/mdsl/provenance.py`)**:
  - Generates `*.provenance.json` sidecar.
  - Records byte-exact SHA-256 source hash, UTC timestamp, OS and library versions, force field, charge model, and resolved protocol parameters (explicit vs default).
  - Guaranteed zero credential fields.
- **Command-Line Interface (`src/mdsl/cli.py`)**:
  - Built with Typer and Rich.
  - Commands: `mdsl check`, `mdsl lint` (with `--list-rules`), `mdsl provenance`, and M1 stubs for `mdsl compile` and `mdsl run`.
- **Reference Protocol (`examples/reference.mdsl`)**: Complete end-to-end reference simulation protocol.
- **Continuous Integration (`.github/workflows/ci.yml`)**: Cross-platform CI matrix testing on `windows-latest` and `ubuntu-latest`.
