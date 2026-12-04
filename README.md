# MDSL (Molecular Dynamics Domain-Specific Language)

MDSL is a declarative domain-specific language for writing molecular dynamics simulation and trajectory analysis protocols.

## Milestone M1 Scope

Milestone M1 delivers the front-end compiler and static audit tools only:
- **Parser (`mdsl check`)**: Lark-based grammar parser (LALR with Earley ambiguity oracle), UTF-8 (with or without BOM) and LF/CRLF support.
- **Semantic & Unit Pass (`mdsl check`)**: Pint dimensional algebra (`A` = ångström), symbol-kind and definition-before-use validation, physical sanity checks, and single-`SYSTEM` enforcement.
- **Pre-Flight Physics Linter (`mdsl lint`)**: Static physics checks (`PL-001`–`PL-007`, `PL-009`, `PL-012`, `PL-013`; `PL-008`, `PL-010`, `PL-011`, `PL-014` are deferred).
- **Provenance Sidecar (`mdsl provenance`)**: Generates `*.provenance.json` with SHA-256 hash, relative source path, tool/library versions, and resolved parameters.

Not implemented in M1:
- `mdsl compile` and `mdsl run` (stubbed with `"not implemented in M1"`; code emitters and OpenMM execution belong to M2+).
- `COMPARE` statements (parsed by grammar, rejected by semantic pass in M1).

## Installation

```bash
pip install -e ".[dev]"
```

## Quick Start

```bash
mdsl check examples/reference.mdsl
mdsl lint examples/reference.mdsl
mdsl lint --list-rules
mdsl provenance examples/reference.mdsl
```
