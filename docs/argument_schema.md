# MDSL Argument Schema Specification (v3)

> **Document Status:** PROPOSAL (v3) — Awaiting Owner Approval  
> **Target Milestone:** M1 (Parser, Semantics, Linter, Provenance)  
> **Specification Authority:** `CLAUDE.md (v0.2.2-alpha)` wins any conflict.  
> **Rules:** Documentation only. No source code. Do not edit `CLAUDE.md`.  
> **Note on Tags:** Every default and proposed allowed value is marked **`[OPEN]`** for owner decision.

---

## 1. Overview & Semantic Rules

The MDSL grammar (`src/mdsl/grammar.lark`) accepts arbitrary keyword arguments in stages and function calls so that the semantic pass can produce exact, user-friendly compile-time diagnostics:
```ebnf
stage: "MINIMIZE" "(" [arg_list] ")"             -> stage_minimize
     | "EQUILIBRATE" IDENT "(" [arg_list] ")"    -> stage_equilibrate
     | "PRODUCE" "(" [arg_list] ")"              -> stage_produce

func_call: IDENT "(" [arg_list] ")"
arg_list: arg ("," arg)*
arg: IDENT "=" expr
?expr: quantity | STRING | IDENT | NUMBER
```

### 1.1 Strict Allowlist of Blocks, Stages, and Functions
Only the following constructs are accepted in M1. Any unlisted function, stage, or argument is deferred and rejected during semantic analysis with a *"did you mean ...?"* suggestion (via string similarity / Levenshtein distance):
- **`EQUILIBRATE` stage:** Accepts only `NVT` and `NPT`. Any other stage identifier (e.g. `NVE`, `NPH`) raises `UnknownStageError`.
- **`PREPARE` functions:** Accepts only `protonate`, `parametrize_ligand`, `solvate`, and `add_ions`. Any other function call raises `UnknownFunctionError`.
- **`COMPUTE` functions:** Accepts only `rmsd`, `rmsf`, `rg`, `sasa`, `hbond_occupancy`, `contact_persistence`, and `mmgbsa`. Any other function call raises `UnknownFunctionError`.
- **Arguments:** Only the arguments explicitly detailed in Sections 5, 6, and 7 are recognized. Any other argument name raises `UnknownArgumentError` with a "did you mean" suggestion.

### 1.2 Argument Uniqueness & Dimension Validation
- **Duplicate Arguments:** Supplying the same argument name more than once within a single stage or function call (e.g. `timestep=2 fs, timestep=1 fs`) is rejected with a `DuplicateArgumentError`.
- **Dimension Validation:** Supplying a quantity with an incompatible physical dimension (e.g. `dist_cutoff=50 ps`) raises a `DimensionError` that explicitly names both the expected dimension (`[length]`) and the given dimension (`[time]`).

### 1.3 Namespace and Symbol Resolution
- **Shared Namespace:** `SELECT` and `COMPUTE` names **share one unified symbol namespace**.
- **Duplicate Symbols:** Re-using any name previously defined in a `SELECT` or `COMPUTE` statement (e.g. defining both `SELECT x = "..."` and `COMPUTE x = rmsd(...)`) raises a `DuplicateSymbolError`.
- **Undefined Symbols:** Referencing an identifier that has not been defined in the shared `SELECT` / `COMPUTE` symbol table (e.g. `target=backbone` where `backbone` was never defined, `HIGHLIGHT pocket`, `SHOW_HBONDS hbonds`, or `COMPARE x VS y`) raises an `UndefinedSymbolError`.

### 1.4 Booleans & Case Sensitivity `[OPEN]`
- **Booleans:** Bare `true` and `false` are parsed as `IDENT` tokens and converted by the semantic pass to boolean `True` and `False`.
- **Case Sensitivity:**
  - The keywords and identifiers `local`, `kaggle`, `amber14`, `hbonds`, `all_bonds`, `none`, `true`, and `false` are strictly lowercase and case-sensitive.
  - `EXPORT` format names are strictly uppercase (`CSV`, `PROVENANCE`), matching the reference protocol.
  - Case conventions are marked `[OPEN]` for owner confirmation.

### 1.5 Trajectory Time Origin for `WINDOW`
- `WINDOW start TO end [STRIDE step]` specifies the analysis slice.
- **Time origin (`t = 0`):** `WINDOW` times are measured starting at the **beginning of the `PRODUCE` stage**. Equilibration phases (`MINIMIZE`, `EQUILIBRATE NVT`, `EQUILIBRATE NPT`) precede production and are not indexed by `WINDOW`.

### 1.6 Provenance Sidecar
- The provenance sidecar (`*.provenance.json`) records the SHA-256 of the source `.mdsl` file, platform, timestamps, versions, force field, charge model, and **all resolved protocol values including applied defaults** (marking whether each value was explicitly specified in the source or applied as a default).

---

## 2. Unit Token Mapping & Dimensional System

Physical quantities consist of a numeric literal and an explicit `UNIT` token: `quantity: NUMBER UNIT`. Bare numbers on dimensional parameters raise `MissingUnitError`.

| Token | Physical Dimension | Pint Definition / Canonical Mapping | Notes |
| :--- | :--- | :--- | :--- |
| `A` | `[length]` | `1.0 * angstrom` (10⁻¹⁰ m) | **CRITICAL:** `A` means ångström, **NOT** Pint's default `ampere`. |
| `angstrom` | `[length]` | `1.0 * angstrom` (10⁻¹⁰ m) | Alias for `A`. |
| `nm` | `[length]` | `1.0 * nanometer` (10⁻⁹ m) | Standard OpenMM length unit. |
| `fs` | `[time]` | `1.0 * femtosecond` (10⁻¹⁵ s) | Integrator step unit. |
| `ps` | `[time]` | `1.0 * picosecond` (10⁻¹² s) | Trajectory write / equilibration unit. |
| `ns` | `[time]` | `1.0 * nanosecond` (10⁻⁹ s) | Production time unit. |
| `us` | `[time]` | `1.0 * microsecond` (10⁻⁶ s) | Long-run time unit. |
| `K` | `[temperature]` | `1.0 * kelvin` | Absolute temperature. |
| `degC` | `[temperature]` | `degree_Celsius` (converted to `K`) | **Offset unit rule:** Converted immediately to kelvin in unit pass. |
| `bar` | `[pressure]` | `1.0 * bar` (10⁵ Pa) | Barostat target pressure. |
| `kJ/mol` | `[energy] / [substance]` | `kilojoule / mole` | Standard energy unit. |
| `kcal/mol` | `[energy] / [substance]` | `kilocalorie / mole` | Pint's `calorie` already equals 4.184 J; mapped directly to `kilocalorie / mole`. |
| `deg` | `[angle]` | `1.0 * degree` (π / 180 rad) | Planar angle unit. |
| `rad` | `[angle]` | `1.0 * radian` | Planar angle unit. |
| `mol/L` | `[substance] / [length]³`| `mole / liter` | Electrolyte / ionic concentration. |

### 2.1 Offset Temperature Unit Handling (`degC`)
Pint raises `OffsetUnitCalculusError` when performing arithmetic operations mixing offset units (`degC`) and multiplicative units (`K`). To guarantee numerical safety:
- **Conversion Rule:** The unit pass converts every temperature literal directly to kelvin (`K`) at parse time:
  $$\text{kelvin} = \text{degC} + 273.15$$
- Subsequent checks, compiler passes, and emitters operate strictly on absolute temperature in kelvin.

### 2.2 Mandatory Unit Conversions for M1 Test Suite
The M1 test suite must explicitly verify:
1. `1 kcal/mol == 4.184 kJ/mol` (within floating-point tolerance).
2. `0 degC == 273.15 K` (exact conversion on temperature scale).
3. `1 A == 0.1 nm` (compared with tolerance `math.isclose(a, b, rel_tol=1e-9)` to account for binary float representation `0.09999999999999999`).

---

## 3. Allowed Values for Enums / Identifiers `[OPEN]`

The grammar uses `IDENT` for directives and properties. Allowed values in M1 are listed below:

| Language Construct | Grammar Rule | Allowed Values | Description |
| :--- | :--- | :--- | :--- |
| `TARGET` | `target_stmt: "TARGET" IDENT` | `local`, `kaggle` `[OPEN]` | Execution backend (ADR-003, ADR-007) |
| `FORCEFIELD` | `system_prop: "FORCEFIELD" IDENT` | `amber14` (only supported in M1) | Biomolecular force field (ADR-005). Any other value raises an unsupported error in M1. |
| `EXPORT FORMAT` | `export_stmt: ... "[" ident_list "]"` | `CSV`, `PROVENANCE` `[OPEN]` | Export table format & audit sidecar |
| `VISUALIZE STYLE` | `vis_prop: ... "STYLE" IDENT` | `sticks`, `cartoon`, `spheres`, `surface`, `lines` `[OPEN]` | PyMOL molecular representation style |
| `constraints` | `stage: ... constraints=IDENT/STRING` | `hbonds`, `all_bonds`, `none` `[OPEN]` | Bond constraint model |

---

## 4. System-Wide Parameters: `cutoff`, `constraints`, `hmr`

Parameters `cutoff`, `constraints`, and `hmr` describe the physical model of the entire molecular system across all stages.

### 4.1 Scope & Stage Application Rule
- `cutoff`, `constraints`, and `hmr` describe the whole system.
- **Propagation:** A value given on any one stage applies to every stage of the protocol.
- **Consistency Rule:** If given on more than one stage within the same `PROTOCOL`, their values **must be equal**. Specifying conflicting values on different stages raises a `ConflictingStageParameterError`.
- If omitted from all stages, standard system-wide defaults are applied:
  - `cutoff`: `1.0 nm` `[OPEN]`
  - `constraints`: `"hbonds"` `[OPEN]`
  - `hmr`: `false` `[OPEN]`

### 4.2 Interaction with Linter Rules `PL-005` and `PL-002`
Rules `PL-005` and `PL-002` inspect the single effective value resolved for the protocol:
- **`PL-005` (WARNING):** Short-range nonbonded cutoff below `0.9 nm` on atomistic biomolecular systems.
  - Reads effective `cutoff`.
  - Emits `[PL-005] [WARNING]` if effective `cutoff < 0.9 nm`.
- **`PL-002` (ERROR):** Follows `CLAUDE.md` Section 7 verbatim:
  - Trigger condition: `timestep` above `2.0 fs` without hydrogen mass repartitioning (`hmr == true`) or constrained X–H bonds (`constraints in ("hbonds", "all_bonds")`).
  - Reads effective `hmr`, effective `constraints`, and stage `timestep`.
  - If `timestep > 2.0 fs` AND neither HMR is enabled nor X–H bonds are constrained, emit `[PL-002] [ERROR]`.

---

## 5. Simulation Stage Schema (`PROTOCOL` block)

Any argument not listed below is rejected with `UnknownArgumentError`.

### 5.1 `MINIMIZE`
Energy minimization stage.

| Argument | Requirement | Type / Dimension | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `max_iterations` | Optional | `INT` (integer ≥ 0) | `5000` `[OPEN]` | Maximum minimization steps. Must be an integer ≥ 0; floats (e.g. `5000.5`) and negative values are rejected. |
| `cutoff` | Optional | `[length]` | `1.0 nm` `[OPEN]` | System nonbonded cutoff (propagates to all stages) |
| `constraints` | Optional | `IDENT` / `STRING` | `"hbonds"` `[OPEN]` | System bond constraints (propagates to all stages) |
| `hmr` | Optional | `IDENT` (boolean) | `false` `[OPEN]` | System HMR flag (propagates to all stages) |

---

### 5.2 `EQUILIBRATE NVT`
Constant volume, constant temperature equilibration.

| Argument | Requirement | Type / Dimension | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `temperature` | **Required** | `[temperature]` | — | Target bath temperature |
| `duration` | **Required** | `[time]` | — | Length of NVT equilibration |
| `timestep` | **Required** | `[time]` | — | Integrator time step |
| `cutoff` | Optional | `[length]` | `1.0 nm` `[OPEN]` | System nonbonded cutoff (propagates to all stages) |
| `constraints` | Optional | `IDENT` / `STRING` | `"hbonds"` `[OPEN]` | System bond constraints (propagates to all stages) |
| `hmr` | Optional | `IDENT` (boolean) | `false` `[OPEN]` | System HMR flag (propagates to all stages) |

---

### 5.3 `EQUILIBRATE NPT`
Constant pressure, constant temperature equilibration.

| Argument | Requirement | Type / Dimension | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `temperature` | **Required** | `[temperature]` | — | Target bath temperature |
| `pressure` | **Required** | `[pressure]` | — | Target barostat pressure |
| `duration` | **Required** | `[time]` | — | Length of NPT equilibration |
| `timestep` | **Required** | `[time]` | — | Integrator time step |
| `cutoff` | Optional | `[length]` | `1.0 nm` `[OPEN]` | System nonbonded cutoff (propagates to all stages) |
| `constraints` | Optional | `IDENT` / `STRING` | `"hbonds"` `[OPEN]` | System bond constraints (propagates to all stages) |
| `hmr` | Optional | `IDENT` (boolean) | `false` `[OPEN]` | System HMR flag (propagates to all stages) |

---

### 5.4 `PRODUCE`
Production molecular dynamics.

| Argument | Requirement | Type / Dimension | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `temperature` | **Required** | `[temperature]` | — | Bath temperature |
| `duration` | **Required** | `[time]` | — | Total production run duration |
| `timestep` | **Required** | `[time]` | — | Integrator time step |
| `save_every` | **Required** | `[time]` | — | Trajectory frame write interval |
| `pressure` | Optional | `[pressure]` | `None` *(constant volume)* `[OPEN]` | Barostat pressure; if omitted, runs at constant volume (NVT) |
| `checkpoint_every`| Optional | `[time]` | `1 ns` `[OPEN]` | State checkpoint cadence for resumability |
| `cutoff` | Optional | `[length]` | `1.0 nm` `[OPEN]` | System nonbonded cutoff (propagates to all stages) |
| `constraints` | Optional | `IDENT` / `STRING` | `"hbonds"` `[OPEN]` | System bond constraints (propagates to all stages) |
| `hmr` | Optional | `IDENT` (boolean) | `false` `[OPEN]` | System HMR flag (propagates to all stages) |

---

## 6. Preparation Calls (`PREPARE` block)

Any function other than `protonate`, `parametrize_ligand`, `solvate`, and `add_ions` is rejected with `UnknownFunctionError`. Any unlisted argument is rejected with `UnknownArgumentError`.

### 6.1 `protonate`
| Argument | Requirement | Type / Dimension | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `ph` | Optional | `NUMBER` (float) | `7.0` `[OPEN]` | Target physiological pH for protonation |

---

### 6.2 `parametrize_ligand`
| Argument | Requirement | Type / Dimension | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `charges` | Optional | `STRING` / `IDENT` | `"nagl"` `[OPEN]` | Charge assignment method |
| `smiles` | Optional | `STRING` | `None` `[OPEN]` | Explicit SMILES string for bond order resolution |
| `model` | Optional | `STRING` | `None` *(no default; decided in M2)* `[OPEN]` | NAGL model checkpoint name |

---

### 6.3 `solvate`
| Argument | Requirement | Type / Dimension | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `padding` | Optional | `[length]` | `1.0 nm` `[OPEN]` | Minimum padding distance from solute to box boundary |
| `water` | Optional | `STRING` / `IDENT` | `"tip3p"` `[OPEN]` | Explicit water model |

---

### 6.4 `add_ions`
| Argument | Requirement | Type / Dimension | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `salt` | Optional | `STRING` / `IDENT` | `"NaCl"` `[OPEN]` | Added salt electrolyte |
| `concentration` | Optional | `[substance] / [length]³` (`mol/L`) | `0.15 mol/L` `[OPEN]` | Salt concentration |

---

## 7. Observable Functions (`COMPUTE` statements)

Any function other than `rmsd`, `rmsf`, `rg`, `sasa`, `hbond_occupancy`, `contact_persistence`, and `mmgbsa` is rejected with `UnknownFunctionError`. Any unlisted argument is rejected with `UnknownArgumentError`.

### 7.1 `rmsd`
| Argument | Requirement | Type / Dimension | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `target` | **Required** | `IDENT` (selection) / `STRING` | — | Evaluated atom selection |
| `ref` | Optional | `STRING` / `IDENT` | `"frame_0"` `[OPEN]` | Reference coordinate frame |
| `align_on` | Optional | `IDENT` (selection) / `STRING` | `None` *(no alignment)* `[OPEN]` | Selection used for structural superposition |

---

### 7.2 `rmsf`
| Argument | Requirement | Type / Dimension | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `target` | **Required** | `IDENT` (selection) / `STRING` | — | Evaluated atom selection |

---

### 7.3 `rg`
| Argument | Requirement | Type / Dimension | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `target` | **Required** | `IDENT` (selection) / `STRING` | — | Evaluated atom selection |

---

### 7.4 `sasa`
| Argument | Requirement | Type / Dimension | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `target` | **Required** | `IDENT` (selection) / `STRING` | — | Evaluated atom selection |

---

### 7.5 `hbond_occupancy`
| Argument | Requirement | Type / Dimension | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `donor` | **Required** | `IDENT` (selection) / `STRING` | — | Donor atom selection |
| `acceptor` | **Required** | `IDENT` (selection) / `STRING` | — | Acceptor atom selection |
| `dist_cutoff` | Optional | `[length]` | `0.35 nm` `[OPEN]` | Distance cutoff (checked by `PL-006`) |
| `angle_cutoff`| Optional | `[angle]` | `135 deg` `[OPEN]` | Angle cutoff (checked by `PL-006`) |

---

### 7.6 `contact_persistence`
| Argument | Requirement | Type / Dimension | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `group1` | **Required** | `IDENT` (selection) / `STRING` | — | First interaction selection |
| `group2` | **Required** | `IDENT` (selection) / `STRING` | — | Second interaction selection |
| `dist_cutoff` | Optional | `[length]` | `0.45 nm` `[OPEN]` | Distance threshold for contact definition |

---

### 7.7 `mmgbsa`
| Argument | Requirement | Type / Dimension | Default | Description |
| :--- | :--- | :--- | :--- | :--- |
| `receptor` | **Required** | `IDENT` (selection) / `STRING` | — | Receptor atom selection |
| `ligand` | **Required** | `IDENT` (selection) / `STRING` | — | Ligand atom selection |
| `solvent_model` | Optional | `STRING` / `IDENT` | `"obc2"` `[OPEN]` | Implicit solvent GB model variant |

---

## 8. Filesystem Access Policy for `check` and `lint`

1. **Default Mode (Pure Static Analysis):**
   - Neither `mdsl check` nor `mdsl lint` reads the local filesystem.
   - Files named in `PROTEIN`, `LIGAND`, `TOPOLOGY`, and `TRAJECTORY` are **never required to exist on disk by default**.
   - Static analysis, syntax validation, dimensional unit checking, and linter rules (including `PL-013` file-extension validation) execute without local file dependencies.
   - **`PL-003` Evaluation:** When trajectory duration is known statically (e.g. from `PRODUCE(duration=...)` in the same file), `PL-003` is fully evaluated. When analyzing an external `TRAJECTORY` file where the duration is not declared in the `.mdsl` script, `lint` explicitly outputs a diagnostic stating that **`PL-003 was not evaluated (external trajectory)`**.
2. **Strict Mode (`--require-files` flag):**
   - When `mdsl check --require-files` or `mdsl lint --require-files` is explicitly invoked, missing input files referenced in the protocol raise `MissingInputFileError` with `line:col` and exit non-zero.
   - No `INFO` severity level or `FILE-001` diagnostic is used.

---

## 9. Complete Summary of `[OPEN]` Items for Owner Approval

| # | Item | Proposed Value | Status |
| :--- | :--- | :--- | :--- |
| 1 | `MINIMIZE` `max_iterations` default | `5000` | `[OPEN]` |
| 2 | Stage effective `cutoff` default | `1.0 nm` | `[OPEN]` |
| 3 | Stage effective `constraints` default | `"hbonds"` | `[OPEN]` |
| 4 | Stage effective `hmr` default | `false` | `[OPEN]` |
| 5 | `PRODUCE` `pressure` default | `None` (constant volume) | `[OPEN]` |
| 6 | `PRODUCE` `checkpoint_every` default | `1 ns` | `[OPEN]` |
| 7 | `protonate` `ph` default | `7.0` | `[OPEN]` |
| 8 | `parametrize_ligand` `charges` default | `"nagl"` | `[OPEN]` |
| 9 | `parametrize_ligand` `model` default | `None` (no default in M1; decided in M2) | `[OPEN]` |
| 10 | `solvate` `padding` default | `1.0 nm` | `[OPEN]` |
| 11 | `solvate` `water` default | `"tip3p"` | `[OPEN]` |
| 12 | `add_ions` `salt` & `concentration` defaults | `"NaCl"`, `0.15 mol/L` | `[OPEN]` |
| 13 | `rmsd` `ref` & `align_on` defaults | `ref="frame_0"`, `align_on=None` | `[OPEN]` |
| 14 | `hbond_occupancy` `dist_cutoff` & `angle_cutoff` defaults | `0.35 nm`, `135 deg` | `[OPEN]` |
| 15 | `contact_persistence` `dist_cutoff` default | `0.45 nm` | `[OPEN]` |
| 16 | `mmgbsa` `solvent_model` default | `"obc2"` | `[OPEN]` |
| 17 | `TARGET` allowed identifiers | `local`, `kaggle` | `[OPEN]` |
| 18 | `EXPORT FORMAT` allowed identifiers | `CSV`, `PROVENANCE` | `[OPEN]` |
| 19 | `VISUALIZE STYLE` allowed identifiers | `sticks`, `cartoon`, `spheres`, `surface`, `lines` | `[OPEN]` |
| 20 | Identifiers case sensitivity | lowercase for directives/values; uppercase for `EXPORT FORMAT` | `[OPEN]` |

---

## 10. Changelog: Changes from v2 to v3

1. **`kcal/mol` mapping corrected:** Mapped directly to Pint `"kilocalorie / mole"`, eliminating the redundant $4.184\times$ factor from v2.
2. **Mandatory unit test conversions:** Added explicit test rules for $1\text{ kcal/mol} = 4.184\text{ kJ/mol}$, $0^\circ\text{C} = 273.15\text{ K}$, and $1\text{ \AA} = 0.1\text{ nm}$ (using tolerance comparison for floating-point safety).
3. **`degC` offset unit handling:** Specified immediate conversion of all temperature literals to kelvin (`K`) during the unit pass to avoid Pint `OffsetUnitCalculusError`.
4. **`FORCEFIELD` in M1 restricted:** Restricted allowed force-field identifier strictly to `amber14` (removed `amber99sb`, `charmm36`, and `openff`). Any other value raises an unsupported error.
5. **Strict block and function allowlists:** Explicitly restricted `EQUILIBRATE` to `NVT`/`NPT`, `PREPARE` to 4 functions, and `COMPUTE` to 7 observables, rejecting all others with `UnknownStageError` / `UnknownFunctionError` and "did you mean" suggestions.
6. **Dimension validation diagnostics:** Specified `DimensionError` naming both expected and actual dimensions for mismatched quantities.
7. **Duplicate arguments:** Specified `DuplicateArgumentError` when an argument is specified more than once in a single call.
8. **System-wide stage parameter propagation:** Explicitly specified that `cutoff`, `constraints`, and `hmr` given on any stage propagate to all stages of the protocol (with consistency enforced).
9. **`max_iterations` validation:** Enforced integer requirement $\ge 0$ (rejecting non-integers and negative numbers).
10. **Unified symbol table:** Explicitly declared that `SELECT` and `COMPUTE` share a single unified symbol namespace.
11. **Case-sensitivity:** Defined lowercase rule for keywords/identifiers (`local`, `kaggle`, `amber14`, `hbonds`, `all_bonds`, `none`, `true`, `false`) and uppercase rule for `EXPORT FORMAT` (`CSV`, `PROVENANCE`), marking them `[OPEN]`.
12. **Authority reference updated:** Updated specification authority reference to `CLAUDE.md (v0.2.2-alpha)`.
