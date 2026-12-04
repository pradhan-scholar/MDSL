"""MDSL Pre-Flight Physics Linter (mdsl lint)."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

from mdsl.semantics import MDSLProgram, QuantityValue, ureg


class MissingInputFileError(Exception):
    """Raised when an input file is missing under --require-files mode."""

    def __init__(self, filename: str, path: str, line: int = 1, column: int = 1) -> None:
        self.filename = filename
        self.path = path
        self.line = line
        self.column = column
        super().__init__(f"{filename}:{line}:{column}: missing input file '{path}'")


@dataclass
class Diagnostic:
    rule_id: str
    severity: Literal["ERROR", "WARNING"]
    filename: str
    line: int
    column: int
    message: str
    rationale: str
    suggested_fix: str

    def format(self) -> str:
        return (
            f"[{self.rule_id}] [{self.severity}] {self.filename}:{self.line}:{self.column} - {self.message}\n"
            f"  Rationale: {self.rationale}\n"
            f"  Fix: {self.suggested_fix}"
        )


@dataclass
class RuleDefinition:
    rule_id: str
    name: str
    severity: Literal["ERROR", "WARNING"]
    status: Literal["implemented", "deferred"]
    description: str
    deferred_reason: str | None = None


ALL_RULES: list[RuleDefinition] = [
    RuleDefinition(
        rule_id="PL-001",
        name="Stage Ordering",
        severity="ERROR",
        status="implemented",
        description="PRODUCE or NPT without prior MINIMIZE and NVT equilibration.",
    ),
    RuleDefinition(
        rule_id="PL-002",
        name="Integrator Timestep",
        severity="ERROR",
        status="implemented",
        description="Timestep above 2.0 fs without hydrogen mass repartitioning or constrained X-H bonds.",
    ),
    RuleDefinition(
        rule_id="PL-003",
        name="Trajectory Frame Indexing",
        severity="ERROR",
        status="implemented",
        description="WINDOW end exceeds trajectory duration, or STRIDE finer than saved frame interval.",
    ),
    RuleDefinition(
        rule_id="PL-004",
        name="Initial Transient Discard",
        severity="WARNING",
        status="implemented",
        description="Equilibrium observable starts at 0 ns without discarding the initial transient.",
    ),
    RuleDefinition(
        rule_id="PL-005",
        name="Nonbonded Cutoff",
        severity="WARNING",
        status="implemented",
        description="Short-range nonbonded cutoff below 0.9 nm on atomistic biomolecular systems.",
    ),
    RuleDefinition(
        rule_id="PL-006",
        name="Hydrogen-Bond Geometry",
        severity="ERROR",
        status="implemented",
        description="H-bond distance cutoff above 0.40 nm or angle cutoff below 120 deg.",
    ),
    RuleDefinition(
        rule_id="PL-007",
        name="Autocorrelation & Window Duration",
        severity="WARNING",
        status="implemented",
        description="Correlated observable without BLOCK_AVG, or analysis window shorter than 20 ns.",
    ),
    RuleDefinition(
        rule_id="PL-008",
        name="Visualization Label Overhead",
        severity="WARNING",
        status="deferred",
        description="VISUALIZE PYMOL with LABELS ON on a selection above 25 residues.",
        deferred_reason="PL-008 needs the number of residues in a selection, which needs the topology file (deferred from M1).",
    ),
    RuleDefinition(
        rule_id="PL-009",
        name="MM-GBSA Sample Count",
        severity="WARNING",
        status="implemented",
        description="MM-GBSA evaluated over fewer than 100 frames or short trajectory.",
    ),
    RuleDefinition(
        rule_id="PL-010",
        name="MM-GBSA Scope Statement",
        severity="WARNING",
        status="deferred",
        description="Advisory that MM-GBSA evaluates relative ranking and omits entropy.",
        deferred_reason="PL-010 needs a report header, which needs an emitter (deferred from M1).",
    ),
    RuleDefinition(
        rule_id="PL-011",
        name="Charge Model Pre-production",
        severity="WARNING",
        status="deferred",
        description="Charge model is marked pre-production or unknown to toolkit.",
        deferred_reason="Requires OpenFF toolkit version and model validation (deferred to M2).",
    ),
    RuleDefinition(
        rule_id="PL-012",
        name="Unit Token in Selection",
        severity="WARNING",
        status="implemented",
        description="Unit token (nm, A, ps, etc.) appears inside a SELECT query string.",
    ),
    RuleDefinition(
        rule_id="PL-013",
        name="Ligand PDB Bond Orders",
        severity="ERROR",
        status="implemented",
        description="LIGAND is a PDB file with no accompanying SDF/mol2/SMILES.",
    ),
    RuleDefinition(
        rule_id="PL-014",
        name="Kaggle Session Limits",
        severity="WARNING",
        status="deferred",
        description="Production duration likely exceeds Kaggle session limit without checkpointing.",
        deferred_reason="Requires verified Kaggle session time limits and GPU runtime metadata (deferred to M3).",
    ),
]


class Linter:
    """Pre-flight physics linter checking an MDSL program for physical validity."""

    def __init__(self, filename: str | Path | None = None, require_files: bool = False) -> None:
        self.filename = str(filename) if filename is not None else "<source>"
        self.require_files = require_files
        self.diagnostics: list[Diagnostic] = []

    def lint(self, program: MDSLProgram) -> list[Diagnostic]:
        self.diagnostics.clear()

        # Check required files if requested
        if self.require_files:
            self._check_required_files(program)

        # PL-001: Stage ordering
        self._check_pl_001(program)

        # PL-002: Timestep stability
        self._check_pl_002(program)

        # PL-003: Frame indexing
        self._check_pl_003(program)

        # PL-004: Initial transient discard
        self._check_pl_004(program)

        # PL-005: Nonbonded cutoff
        self._check_pl_005(program)

        # PL-006: Hydrogen-bond geometry
        self._check_pl_006(program)

        # PL-007: Autocorrelation & window duration
        self._check_pl_007(program)

        # PL-009: MM-GBSA frame count (WINDOW/STRIDE only)
        self._check_pl_009(program)

        # PL-012: Unit token in selection strings
        self._check_pl_012(program)

        # PL-013: Ligand PDB bond orders
        self._check_pl_013(program)

        return list(self.diagnostics)

    def _check_required_files(self, program: MDSLProgram) -> None:
        if program.system is None:
            return
        sys = program.system
        base_dir = Path(self.filename).parent if self.filename != "<source>" else Path.cwd()

        for attr in ("protein", "ligand", "topology", "trajectory"):
            path_str = getattr(sys, attr)
            if path_str:
                p = Path(path_str)
                full_p = p if p.is_absolute() else base_dir / p
                if not full_p.exists():
                    prop_loc = sys.prop_locs.get(attr, sys.loc)
                    raise MissingInputFileError(self.filename, path_str, prop_loc.line, prop_loc.column)

    def _check_pl_001(self, program: MDSLProgram) -> None:
        """PL-001 (ERROR): PRODUCE or NPT without prior MINIMIZE and NVT."""
        if program.protocol is None:
            return

        has_min = False
        has_nvt = False

        for stage in program.protocol.stages:
            if stage.stage_type == "MINIMIZE":
                has_min = True
            elif stage.stage_type == "EQUILIBRATE_NVT":
                has_nvt = True
            elif stage.stage_type in ("EQUILIBRATE_NPT", "PRODUCE"):
                if not has_min or not has_nvt:
                    missing = []
                    if not has_min:
                        missing.append("MINIMIZE")
                    if not has_nvt:
                        missing.append("EQUILIBRATE NVT")
                    self.diagnostics.append(
                        Diagnostic(
                            rule_id="PL-001",
                            severity="ERROR",
                            filename=self.filename,
                            line=stage.loc.line,
                            column=stage.loc.column,
                            message=f"{stage.name} defined without prior {' and '.join(missing)} stage(s).",
                            rationale="Unrelaxed clashes blow up the integrator.",
                            suggested_fix="Add MINIMIZE() and EQUILIBRATE NVT(...) before EQUILIBRATE NPT or PRODUCE.",
                        )
                    )

    def _check_pl_002(self, program: MDSLProgram) -> None:
        """PL-002 (ERROR): timestep above 2.0 fs without HMR or constrained X-H bonds."""
        if program.protocol is None or program.effective_params is None:
            return

        eff_hmr = program.effective_params.hmr
        eff_constraints = program.effective_params.constraints
        has_fast_support = eff_hmr or (eff_constraints in ("hbonds", "all_bonds"))

        two_fs = (2.0 * ureg.femtosecond).to("femtosecond").magnitude

        for stage in program.protocol.stages:
            if "timestep" in stage.args:
                q_ts: QuantityValue = stage.args["timestep"]
                ts_fs = q_ts.to("femtosecond").magnitude
                if ts_fs > two_fs and not has_fast_support:
                    self.diagnostics.append(
                        Diagnostic(
                            rule_id="PL-002",
                            severity="ERROR",
                            filename=self.filename,
                            line=q_ts.loc.line,
                            column=q_ts.loc.column,
                            message=f"Timestep {q_ts.magnitude} {q_ts.unit} exceeds 2.0 fs without HMR or X-H bond constraints.",
                            rationale="Fast X–H vibrations make integration unstable.",
                            suggested_fix="Set timestep <= 2 fs, enable hmr=true, or set constraints=\"hbonds\" or \"all_bonds\".",
                        )
                    )

    def _check_pl_003(self, program: MDSLProgram) -> None:
        """PL-003 (ERROR): WINDOW end exceeds trajectory duration, or STRIDE finer than save interval."""
        if program.window is None:
            return

        window = program.window

        # Check if PRODUCE is defined in the same file
        produce_stage = None
        if program.protocol is None:
            produce_stage = None
        else:
            for stage in program.protocol.stages:
                if stage.stage_type == "PRODUCE":
                    produce_stage = stage
                    break

        if produce_stage is not None:
            dur_q: QuantityValue = produce_stage.args["duration"]
            save_q: QuantityValue = produce_stage.args["save_every"]

            dur_ps = dur_q.to("picosecond").magnitude
            end_ps = window.end.to("picosecond").magnitude

            if end_ps > dur_ps:
                self.diagnostics.append(
                    Diagnostic(
                        rule_id="PL-003",
                        severity="ERROR",
                        filename=self.filename,
                        line=window.end.loc.line,
                        column=window.end.loc.column,
                        message=f"WINDOW end ({window.end.magnitude} {window.end.unit}) exceeds trajectory duration ({dur_q.magnitude} {dur_q.unit}).",
                        rationale="Out-of-range frame indexing.",
                        suggested_fix=f"Ensure WINDOW end is <= {dur_q.magnitude} {dur_q.unit}.",
                    )
                )

            if window.stride is not None:
                stride_ps = window.stride.to("picosecond").magnitude
                save_ps = save_q.to("picosecond").magnitude
                if stride_ps < save_ps:
                    self.diagnostics.append(
                        Diagnostic(
                            rule_id="PL-003",
                            severity="ERROR",
                            filename=self.filename,
                            line=window.stride.loc.line,
                            column=window.stride.loc.column,
                            message=f"WINDOW STRIDE ({window.stride.magnitude} {window.stride.unit}) is finer than trajectory save_every ({save_q.magnitude} {save_q.unit}).",
                            rationale="Out-of-range frame indexing.",
                            suggested_fix=f"Set STRIDE >= {save_q.magnitude} {save_q.unit}.",
                        )
                    )
        else:
            # Trajectory is external; duration is unknown statically
            self.diagnostics.append(
                Diagnostic(
                    rule_id="PL-003",
                    severity="WARNING",
                    filename=self.filename,
                    line=window.loc.line,
                    column=window.loc.column,
                    message="PL-003 was not evaluated (external trajectory of unknown duration).",
                    rationale="Static analysis cannot determine duration of external trajectory without loading frames.",
                    suggested_fix="Verify analysis WINDOW against external trajectory frame count.",
                )
            )

    def _check_pl_004(self, program: MDSLProgram) -> None:
        """PL-004 (WARNING): Equilibrium observable starts at 0 ns without discarding initial transient."""
        # Check if any equilibrium observables are computed
        if not program.computes:
            return

        if program.window is not None:
            start_ns = program.window.start.to("nanosecond").magnitude
            if start_ns == 0.0:
                self.diagnostics.append(
                    Diagnostic(
                        rule_id="PL-004",
                        severity="WARNING",
                        filename=self.filename,
                        line=program.window.start.loc.line,
                        column=program.window.start.loc.column,
                        message="WINDOW starts at 0 ns without discarding initial equilibration transient.",
                        rationale="Relaxation drift biases averages.",
                        suggested_fix="Discard the first 10% of the trajectory (e.g. set WINDOW start > 0 ns).",
                    )
                )

    def _check_pl_005(self, program: MDSLProgram) -> None:
        """PL-005 (WARNING): Short-range nonbonded cutoff below 0.9 nm."""
        if program.effective_params is None:
            return

        cutoff_q = program.effective_params.cutoff
        cutoff_nm = cutoff_q.to("nanometer").magnitude

        if cutoff_nm < 0.9:
            self.diagnostics.append(
                Diagnostic(
                    rule_id="PL-005",
                    severity="WARNING",
                    filename=self.filename,
                    line=cutoff_q.loc.line,
                    column=cutoff_q.loc.column,
                    message=f"Effective nonbonded cutoff ({cutoff_q.magnitude} {cutoff_q.unit}) is below 0.9 nm.",
                    rationale="Truncation below force-field calibration distorts electrostatics.",
                    suggested_fix="Increase cutoff to at least 0.9 nm (typically 1.0 nm).",
                )
            )

    def _check_pl_006(self, program: MDSLProgram) -> None:
        """PL-006 (ERROR): H-bond distance cutoff above 0.40 nm or angle cutoff below 120 deg."""
        for c_name, compute_stmt in program.computes.items():
            if compute_stmt.call.name == "hbond_occupancy":
                args = compute_stmt.call.args
                if "dist_cutoff" in args:
                    dist_q: QuantityValue = args["dist_cutoff"]
                    if dist_q.to("nanometer").magnitude > 0.40:
                        self.diagnostics.append(
                            Diagnostic(
                                rule_id="PL-006",
                                severity="ERROR",
                                filename=self.filename,
                                line=dist_q.loc.line,
                                column=dist_q.loc.column,
                                message=f"H-bond distance cutoff ({dist_q.magnitude} {dist_q.unit}) exceeds 0.40 nm.",
                                rationale="Permissive geometry counts weak contacts as H-bonds.",
                                suggested_fix="Set dist_cutoff <= 0.40 nm (typically 0.35 nm).",
                            )
                        )
                if "angle_cutoff" in args:
                    angle_q: QuantityValue = args["angle_cutoff"]
                    if angle_q.to("degree").magnitude < 120.0:
                        self.diagnostics.append(
                            Diagnostic(
                                rule_id="PL-006",
                                severity="ERROR",
                                filename=self.filename,
                                line=angle_q.loc.line,
                                column=angle_q.loc.column,
                                message=f"H-bond angle cutoff ({angle_q.magnitude} {angle_q.unit}) is below 120 deg.",
                                rationale="Permissive geometry counts weak contacts as H-bonds.",
                                suggested_fix="Set angle_cutoff >= 120 deg (typically 135 deg).",
                            )
                        )

    def _check_pl_007(self, program: MDSLProgram) -> None:
        """PL-007 (WARNING): Correlated observable without BLOCK_AVG, or window shorter than 20 ns."""
        correlated_funcs = {"rmsd", "rg", "mmgbsa"}

        # 1. Missing BLOCK_AVG on correlated observables
        for c_name, compute in program.computes.items():
            if compute.call.name in correlated_funcs and compute.block_avg is None:
                self.diagnostics.append(
                    Diagnostic(
                        rule_id="PL-007",
                        severity="WARNING",
                        filename=self.filename,
                        line=compute.loc.line,
                        column=compute.loc.column,
                        message=f"Correlated observable '{c_name}' computed without BLOCK_AVG.",
                        rationale="Adjacent frames are autocorrelated.",
                        suggested_fix=f"Append 'BLOCK_AVG <n>' to COMPUTE {c_name}.",
                    )
                )

        # 2. Window duration shorter than 20 ns
        if program.window is not None:
            win_dur_ns = (program.window.end.to("nanosecond").magnitude - program.window.start.to("nanosecond").magnitude)
            if win_dur_ns < 20.0:
                self.diagnostics.append(
                    Diagnostic(
                        rule_id="PL-007",
                        severity="WARNING",
                        filename=self.filename,
                        line=program.window.loc.line,
                        column=program.window.loc.column,
                        message=f"Analysis WINDOW duration ({win_dur_ns:.1f} ns) is shorter than 20 ns.",
                        rationale="Adjacent frames are autocorrelated.",
                        suggested_fix="Extend analysis WINDOW duration to at least 20 ns.",
                    )
                )

    def _check_pl_009(self, program: MDSLProgram) -> None:
        """PL-009 (WARNING): mmgbsa evaluated over fewer than 100 frames.

        Section 6.6 item 5: check only the frame count that WINDOW and STRIDE imply.
        Minimum of 100 frames is a placeholder [OPEN].
        """
        has_mmgbsa = any(c.call.name == "mmgbsa" for c in program.computes.values())
        if not has_mmgbsa or program.window is None:
            return

        # Only use WINDOW STRIDE — do not fall back to save_every (6.6 item 5)
        if program.window.stride is None:
            return

        stride_ps = program.window.stride.to("picosecond").magnitude
        if stride_ps <= 0:
            return

        win_ps = (
            program.window.end.to("picosecond").magnitude
            - program.window.start.to("picosecond").magnitude
        )
        num_frames = win_ps / stride_ps
        if num_frames < 100:
            for c_name, c in program.computes.items():
                if c.call.name == "mmgbsa":
                    self.diagnostics.append(
                        Diagnostic(
                            rule_id="PL-009",
                            severity="WARNING",
                            filename=self.filename,
                            line=c.loc.line,
                            column=c.loc.column,
                            message=f"MM-GBSA observable '{c_name}' samples only ~{int(num_frames)} frames (< 100 frames).",
                            rationale="Too few samples give an unreliable mean and uncertainty.",
                            suggested_fix="Sample at least 100 frames across the trajectory window.",
                        )
                    )

    def _check_pl_012(self, program: MDSLProgram) -> None:
        """PL-012 (WARNING): Unit token in selection strings."""
        unit_tokens = {"nm", "a", "angstrom", "fs", "ps", "ns", "us", "kj/mol", "kcal/mol", "k", "degc", "deg", "rad", "bar", "mol/l"}
        word_re = re.compile(r"\b([a-zA-Z/]+)\b")

        for sel_name, sel_stmt in program.selections.items():
            words = word_re.findall(sel_stmt.query.lower())
            found_units = [w for w in words if w in unit_tokens]
            if found_units:
                self.diagnostics.append(
                    Diagnostic(
                        rule_id="PL-012",
                        severity="WARNING",
                        filename=self.filename,
                        line=sel_stmt.loc.line,
                        column=sel_stmt.loc.column,
                        message=f"Selection '{sel_name}' contains physical unit token(s): {', '.join(found_units)}.",
                        rationale="Selection strings are not unit-checked and distance units there follow MDAnalysis conventions, not MDSL's.",
                        suggested_fix="Remove unit tokens from the selection query; MDAnalysis distances are in bare ångströms.",
                    )
                )

    def _check_pl_013(self, program: MDSLProgram) -> None:
        """PL-013 (ERROR): LIGAND is a PDB file with no accompanying SDF/mol2/SMILES."""
        if program.system is None or program.system.ligand is None:
            return

        ligand_path = program.system.ligand.lower()
        if ligand_path.endswith(".pdb"):
            # Check if smiles was supplied in parametrize_ligand
            has_smiles = False
            for call in program.prepare_calls:
                if call.name == "parametrize_ligand" and "smiles" in call.args and call.args["smiles"]:
                    has_smiles = True
                    break

            if not has_smiles:
                ligand_loc = program.system.prop_locs.get("ligand", program.system.loc)
                self.diagnostics.append(
                    Diagnostic(
                        rule_id="PL-013",
                        severity="ERROR",
                        filename=self.filename,
                        line=ligand_loc.line,
                        column=ligand_loc.column,
                        message=f"LIGAND '{program.system.ligand}' is a PDB file without bond orders or SMILES.",
                        rationale="PDB lacks bond orders, so protonation and charges would be wrong.",
                        suggested_fix="Supply ligand as SDF/mol2, or provide smiles=\"...\" in parametrize_ligand().",
                    )
                )


def lint_program(program: MDSLProgram, filename: str | Path | None = None, require_files: bool = False) -> list[Diagnostic]:
    """Run physics linter on an analyzed MDSLProgram."""
    linter = Linter(filename=filename, require_files=require_files)
    return linter.lint(program)


def lint_source(source_text: str, filename: str | Path | None = None, require_files: bool = False) -> list[Diagnostic]:
    """Parse, analyze, and lint MDSL source text."""
    from mdsl.semantics import analyze_source

    program = analyze_source(source_text, filename=filename)
    return lint_program(program, filename=filename, require_files=require_files)
