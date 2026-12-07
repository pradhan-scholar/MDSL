"""Standalone local OpenMM script emitter for MDSL (Milestone M2a).

Emits one deterministic, human-readable Python script per protocol
(`<system>_<protocol>_local.py`) with zero runtime dependency on `mdsl`.
Never imports `openmm` or `pdbfixer` at compile time.
"""

from __future__ import annotations

import hashlib
import math
from pathlib import Path
from typing import Any

import mdsl
from mdsl.linter import lint_program
from mdsl.semantics import (
    ALLOWED_TARGETS,
    MDSLProgram,
    QuantityValue,
    SourceLocation,
    Stage,
    analyze_source,
)

WATER_MODEL_MAP: dict[str, tuple[str, str]] = {
    "tip3p": ("amber14/tip3p.xml", "tip3p"),
    "tip3pfb": ("amber14/tip3pfb.xml", "tip3pfb"),
    "spce": ("amber14/spce.xml", "spce"),
    "opc": ("amber14/opc.xml", "opc"),
}

SALT_ION_MAP: dict[str, tuple[str, str]] = {
    "NaCl": ("Na+", "Cl-"),
    "KCl": ("K+", "Cl-"),
}

CONSTRAINTS_MAP: dict[str, str] = {
    "hbonds": "app.HBonds",
    "all_bonds": "app.AllBonds",
    "none": "None",
}

DEFAULT_SEED = 42
DEFAULT_FRICTION_PER_PS = 1.0
DEFAULT_HMR_MASS_AMU = 3.0
DEFAULT_BAROSTAT_INTERVAL = 25


class MDSLCompileError(Exception):
    """Raised when an MDSL program cannot be compiled by the M2a local emitter."""

    def __init__(
        self,
        message: str,
        filename: str | Path | None = None,
        line: int | None = None,
        column: int | None = None,
    ) -> None:
        self.filename = str(filename) if filename is not None else "<source>"
        self.line = line if line is not None else 1
        self.column = column if column is not None else 1
        self.raw_message = message
        super().__init__(f"{self.filename}:{self.line}:{self.column}: compile error: {message}")


def _whole_step_count(
    numerator: QuantityValue,
    timestep: QuantityValue,
    arg_name: str,
    filename: str,
) -> int:
    """Compute exact integer step count = numerator / timestep, or raise MDSLCompileError."""
    num_ps = float(numerator.to("ps").magnitude)
    dt_ps = float(timestep.to("ps").magnitude)
    ratio = num_ps / dt_ps
    nearest = round(ratio)
    if nearest < 1 or not math.isclose(ratio, nearest, rel_tol=1e-6, abs_tol=1e-9):
        raise MDSLCompileError(
            f"'{arg_name}' ({numerator.magnitude} {numerator.unit}) must be a positive whole multiple of "
            f"'timestep' ({timestep.magnitude} {timestep.unit}); got ratio {ratio:.6g}",
            filename,
            numerator.loc.line,
            numerator.loc.column,
        )
    return int(nearest)


def _orig_comment(orig: QuantityValue | None, target_unit: str, default_note: str = "") -> str:
    """Return an end-of-line comment showing the original .mdsl literal."""
    if orig is None:
        return f"  # {default_note}" if default_note else ""
    return f"  # {orig.magnitude} {orig.unit} -> {target_unit}"


def _resolve_target(program: MDSLProgram, target_override: str | None, filename: str) -> str:
    """Resolve and validate execution target per D2."""
    if target_override is not None:
        if target_override not in ALLOWED_TARGETS:
            allowed = ", ".join(sorted(ALLOWED_TARGETS))
            raise MDSLCompileError(
                f"Unknown target '{target_override}'. Allowed values: {allowed}. "
                "Note: 'kaggle' is not implemented until M3.",
                filename,
            )
        effective = target_override
    elif program.target is not None:
        effective = program.target.target
    else:
        allowed = ", ".join(sorted(ALLOWED_TARGETS))
        raise MDSLCompileError(
            f"No TARGET specified in file or via --target. Allowed values: {allowed} "
            "('kaggle' is not implemented until M3).",
            filename,
        )

    if effective == "kaggle":
        loc = program.target.loc if program.target else SourceLocation(filename, 1, 1)
        raise MDSLCompileError(
            "Kaggle target is not implemented until M3",
            filename,
            loc.line,
            loc.column,
        )
    return effective


def _validate_m2a_scope(program: MDSLProgram, filename: str) -> None:
    """Enforce D1, D3, and M2a silent-ignore ban."""
    # D3: Lint gate (without filesystem check)
    diags = lint_program(program, filename=filename, require_files=False)
    errors = [d for d in diags if d.severity == "ERROR"]
    if errors:
        first = errors[0]
        raise MDSLCompileError(
            f"Lint error [{first.rule_id}]: {first.message}",
            filename,
            first.line,
            first.column,
        )

    # D1: Exactly one PROTOCOL block
    if len(program.protocols) != 1:
        loc = program.protocols[1].loc if len(program.protocols) > 1 else SourceLocation(filename, 1, 1)
        raise MDSLCompileError(
            f"M2a requires exactly one PROTOCOL block, found {len(program.protocols)}.",
            filename,
            loc.line,
            loc.column,
        )

    # SYSTEM checks
    if program.system is None:
        raise MDSLCompileError("Missing SYSTEM block.", filename)
    sys_blk = program.system
    if sys_blk.ligand is not None:
        loc = sys_blk.prop_locs.get("ligand", sys_blk.loc)
        raise MDSLCompileError(
            "LIGAND is not supported by the M2a local emitter (available in M2b).",
            filename,
            loc.line,
            loc.column,
        )
    if sys_blk.topology is not None or sys_blk.trajectory is not None:
        loc = sys_blk.prop_locs.get("topology") or sys_blk.prop_locs.get("trajectory") or sys_blk.loc
        raise MDSLCompileError(
            "TOPOLOGY/TRAJECTORY inputs are not supported by the M2a local emitter.",
            filename,
            loc.line,
            loc.column,
        )
    if sys_blk.protein is None:
        raise MDSLCompileError(
            "SYSTEM block must specify PROTEIN for M2a compilation.",
            filename,
            sys_blk.loc.line,
            sys_blk.loc.column,
        )
    if sys_blk.forcefield != "amber14":
        loc = sys_blk.prop_locs.get("forcefield", sys_blk.loc)
        raise MDSLCompileError(
            f"Unsupported or missing FORCEFIELD '{sys_blk.forcefield}'. M2a requires 'amber14'.",
            filename,
            loc.line,
            loc.column,
        )

    # PREPARE checks
    for call in program.prepare_calls:
        if call.name == "parametrize_ligand":
            raise MDSLCompileError(
                "PREPARE call 'parametrize_ligand' is not supported by the M2a local emitter (available in M2b).",
                filename,
                call.loc.line,
                call.loc.column,
            )
        if call.name not in ("protonate", "solvate", "add_ions"):
            raise MDSLCompileError(
                f"PREPARE call '{call.name}' is not supported by the M2a local emitter.",
                filename,
                call.loc.line,
                call.loc.column,
            )

    # Analysis / visualization / export silent-ignore ban
    if program.computes:
        first_c = next(iter(program.computes.values()))
        raise MDSLCompileError(
            "COMPUTE analysis observables are not supported by the M2a local emitter (planned for M2.5).",
            filename,
            first_c.loc.line,
            first_c.loc.column,
        )
    if program.window is not None:
        raise MDSLCompileError(
            "WINDOW is not supported by the M2a local emitter (planned for M2.5).",
            filename,
            program.window.loc.line,
            program.window.loc.column,
        )
    if program.visualizes:
        raise MDSLCompileError(
            "VISUALIZE is not supported by the M2a local emitter.",
            filename,
            program.visualizes[0].loc.line,
            program.visualizes[0].loc.column,
        )
    if program.exports:
        raise MDSLCompileError(
            "EXPORT is not supported by the M2a local emitter (planned for M2.5).",
            filename,
            program.exports[0].loc.line,
            program.exports[0].loc.column,
        )


def emit_local_script(
    program: MDSLProgram,
    source_text: str,
    filename: str | Path = "<source>",
    target_override: str | None = None,
) -> tuple[str, str]:
    """Compile a validated MDSLProgram into a standalone local OpenMM Python script.

    Returns:
        (script_filename, script_source)
    """
    fname = str(filename)
    _resolve_target(program, target_override, fname)
    _validate_m2a_scope(program, fname)

    assert program.system is not None
    assert program.protocol is not None
    assert program.effective_params is not None

    sys_blk = program.system
    proto = program.protocol
    eff = program.effective_params
    source_sha256 = hashlib.sha256(source_text.encode("utf-8")).hexdigest()

    # Resolve PREPARE calls with M2a schema defaults
    ph_val = 7.0
    protonate_line = sys_blk.loc.line
    padding_q: QuantityValue | None = None
    padding_nm = 1.0
    water_key = "tip3p"
    solvate_line = sys_blk.loc.line
    salt_key = "NaCl"
    conc_q: QuantityValue | None = None
    conc_molar = 0.15
    ions_line = sys_blk.loc.line
    has_solvate = False
    has_add_ions = False

    for call in program.prepare_calls:
        if call.name == "protonate":
            protonate_line = call.loc.line
            ph_val = float(call.args.get("ph", 7.0))
        elif call.name == "solvate":
            has_solvate = True
            solvate_line = call.loc.line
            if "padding" in call.args:
                padding_q = call.args["padding"]
                assert padding_q is not None
                padding_nm = float(padding_q.to("nm").magnitude)
            water_key = str(call.args.get("water", "tip3p"))
            if water_key not in WATER_MODEL_MAP:
                w_loc = call.arg_locs.get("water", call.loc)
                raise MDSLCompileError(
                    f"Water model '{water_key}' is not supported by the M2a local emitter. "
                    f"Supported: {', '.join(sorted(WATER_MODEL_MAP))}",
                    fname,
                    w_loc.line,
                    w_loc.column,
                )
        elif call.name == "add_ions":
            has_add_ions = True
            ions_line = call.loc.line
            salt_key = str(call.args.get("salt", "NaCl"))
            if salt_key not in SALT_ION_MAP:
                s_loc = call.arg_locs.get("salt", call.loc)
                raise MDSLCompileError(
                    f"Salt '{salt_key}' is not supported by the M2a local emitter. "
                    f"Supported: {', '.join(sorted(SALT_ION_MAP))}",
                    fname,
                    s_loc.line,
                    s_loc.column,
                )
            if "concentration" in call.args:
                conc_q = call.args["concentration"]
                assert conc_q is not None
                conc_molar = float(conc_q.to("mol/L").magnitude)

    water_xml, openmm_water_model = WATER_MODEL_MAP[water_key]
    pos_ion, neg_ion = SALT_ION_MAP[salt_key]

    cutoff_nm = float(eff.cutoff.to("nm").magnitude)
    constraints_expr = CONSTRAINTS_MAP[eff.constraints]
    hmr_expr = f"{DEFAULT_HMR_MASS_AMU} * unit.amu" if eff.hmr else "None"

    # Pre-validate stage step counts before emitting
    stage_plans: list[dict[str, Any]] = []
    for stage in proto.stages:
        stage_plans.append(_plan_stage(stage, fname))

    script_filename = f"{sys_blk.name}_{proto.name}_local.py"
    out_subdir = f"{sys_blk.name}_{proto.name}"

    lines: list[str] = [
        "#!/usr/bin/env python3",
        f'"""Standalone MDSL local OpenMM script for {sys_blk.name} ({proto.name}).',
        "",
        f"Generated by MDSL v{mdsl.__version__}",
        f"Source SHA-256: {source_sha256}",
        '"""',
        "",
        "from __future__ import annotations",
        "",
        "import argparse",
        "import json",
        "import sys",
        "from datetime import datetime, timezone",
        "from pathlib import Path",
        "",
        "import openmm",
        "from openmm import app, unit",
        "from pdbfixer import PDBFixer",
        "",
        "# --- 1. Configuration & CLI Arguments ---",
        f"SYSTEM_NAME = {sys_blk.name!r}",
        f"PROTOCOL_NAME = {proto.name!r}",
        f"PROTEIN_PATH = {sys_blk.protein!r}  # line {sys_blk.prop_locs.get('protein', sys_blk.loc).line}",
        f"FORCEFIELD_NAME = {sys_blk.forcefield!r}",
        f"SOURCE_SHA256 = {source_sha256!r}",
        f"MDSL_VERSION = {mdsl.__version__!r}",
        f"DEFAULT_SEED = {DEFAULT_SEED}",
        "",
        "",
        "def _parse_args() -> argparse.Namespace:",
        '    parser = argparse.ArgumentParser(description=f"Run MDSL protocol {PROTOCOL_NAME} for {SYSTEM_NAME}")',
        '    parser.add_argument("--seed", type=int, default=DEFAULT_SEED, help="Integrator RNG seed (default: 42)")',
        '    parser.add_argument("--platform", type=str, default=None, help="OpenMM platform override (CUDA, OpenCL, CPU, Reference)")',
        '    parser.add_argument("--resume", action="store_true", help="Resume production from last saved checkpoint_state.xml")',
        "    return parser.parse_args()",
        "",
        "",
        "def _select_platform(requested: str | None) -> tuple[openmm.Platform, str]:",
        "    available = [openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())]",
        "    if requested is not None:",
        "        if requested not in available:",
        '            print(f"Error: requested platform {requested!r} not available. Available: {available}", file=sys.stderr)',
        "            sys.exit(1)",
        "        return openmm.Platform.getPlatformByName(requested), requested",
        '    for candidate in ("CUDA", "OpenCL", "CPU", "Reference"):',
        "        if candidate in available:",
        "            return openmm.Platform.getPlatformByName(candidate), candidate",
        '    print(f"Error: no usable OpenMM platform found. Available: {available}", file=sys.stderr)',
        "    sys.exit(1)",
        "",
        "",
        "def main() -> None:",
        "    args = _parse_args()",
        "    start_utc = datetime.now(timezone.utc).isoformat()",
        "",
        "    # --- 2. Input Validation & Output Directory ---",
        "    protein_file = Path(PROTEIN_PATH)",
        "    if not protein_file.is_file():",
        '        print(f"Error: input protein file not found: {protein_file}", file=sys.stderr)',
        "        sys.exit(2)",
        "",
        f"    out_dir = Path('mdsl_out') / {out_subdir!r}",
        "    out_dir.mkdir(parents=True, exist_ok=True)",
        "",
        f"    # --- 3. Protein Repair, Protonation & Solvation (D7/D8, protonate line {protonate_line}) ---",
        "    prepared_pdb = out_dir / 'prepared.pdb'",
        f"    forcefield = app.ForceField('amber14-all.xml', {water_xml!r})",
        "    if args.resume and (out_dir / 'checkpoint_state.xml').is_file() and prepared_pdb.is_file():",
        "        print('Loading existing prepared.pdb for --resume...')",
        "        pdb = app.PDBFile(str(prepared_pdb))",
        "        topology, positions = pdb.topology, pdb.positions",
        "    else:",
        "        fixer = PDBFixer(filename=str(protein_file))",
        "        fixer.removeHeterogens(keepWater=False)",
        "        fixer.findMissingResidues()",
        "        if fixer.missingResidues:",
        '            print(f"WARNING: Missing residues detected (not built by default): {dict(fixer.missingResidues)}")',
        "            fixer.missingResidues = {}",
        "        fixer.findNonstandardResidues()",
        "        if fixer.nonstandardResidues:",
        '            print(f"Replacing non-standard residues with PDBFixer defaults: {fixer.nonstandardResidues}")',
        "            fixer.replaceNonstandardResidues()",
        "        fixer.findMissingAtoms()",
        "        fixer.addMissingAtoms()",
        f"        fixer.addMissingHydrogens({ph_val!r})",
        "",
        f"        # --- 4. Force Field, Solvation & Ions (D8, solvate line {solvate_line}, ions line {ions_line}) ---",
        "        modeller = app.Modeller(fixer.topology, fixer.positions)",
    ]

    if has_solvate or has_add_ions:
        pad_cmt = _orig_comment(padding_q, "nm", "default 1.0 nm")
        conc_cmt = _orig_comment(
            conc_q,
            "mol/L",
            "default 0.15 mol/L" if has_add_ions else "no add_ions call",
        )
        eff_conc = conc_molar if has_add_ions else 0.0
        lines.extend([
            "        modeller.addSolvent(",
            "            forcefield,",
            f"            model={openmm_water_model!r},",
            f"            padding={padding_nm!r} * unit.nanometer,{pad_cmt}",
            f"            ionicStrength={eff_conc!r} * unit.molar,{conc_cmt}",
            f"            positiveIon={pos_ion!r},",
            f"            negativeIon={neg_ion!r},",
            "        )",
        ])

    lines.extend([
        "        with prepared_pdb.open('w', encoding='utf-8', newline='\\n') as f:",
        "            app.PDBFile.writeFile(modeller.topology, modeller.positions, f)",
        "        topology, positions = modeller.topology, modeller.positions",
        "",
        "    # --- 5. OpenMM System & Platform Selection (D8) ---",
        f"    cutoff_nm = {cutoff_nm!r}{_orig_comment(eff.cutoff, 'nm')}",
        "    system = forcefield.createSystem(",
        "        topology,",
        "        nonbondedMethod=app.PME,",
        "        nonbondedCutoff=cutoff_nm * unit.nanometer,",
        f"        constraints={constraints_expr},",
        f"        hydrogenMass={hmr_expr},",
        "    )",
        "    platform, platform_name = _select_platform(args.platform)",
        '    print(f"Using OpenMM {openmm.__version__} on platform: {platform_name}")',
        "",
        "    # --- 6. Simulation Stages ---",
        "    # Initial context for minimization / stage setup",
        "    integrator = openmm.LangevinMiddleIntegrator(",
        "        300.0 * unit.kelvin,",
        f"        {DEFAULT_FRICTION_PER_PS!r} / unit.picosecond,",
        "        0.002 * unit.picosecond,",
        "    )",
        "    integrator.setRandomNumberSeed(args.seed)",
        "    simulation = app.Simulation(topology, system, integrator, platform)",
        "    simulation.context.setPositions(positions)",
        "    barostat_added = False",
        "    resumed_run = False",
    ])

    for idx, plan in enumerate(stage_plans, start=1):
        lines.append("")
        lines.extend(_emit_stage_block(idx, plan))

    lines.extend([
        "",
        "    final_state_path = out_dir / 'final_state.xml'",
        "    simulation.saveState(str(final_state_path))",
        "",
        "    # --- 7. Run Metadata (run.json, D6) ---",
        "    try:",
        "        precision = platform.getPropertyValue(simulation.context, 'Precision')",
        "    except Exception:",
        "        precision = 'default'",
        "    end_utc = datetime.now(timezone.utc).isoformat()",
        "    run_meta = {",
        "        'system': SYSTEM_NAME,",
        "        'protocol': PROTOCOL_NAME,",
        "        'source_sha256': SOURCE_SHA256,",
        "        'mdsl_version': MDSL_VERSION,",
        "        'openmm_version': openmm.__version__,",
        "        'forcefield': FORCEFIELD_NAME,",
        f"        'water_model': {water_key!r},",
        "        'platform': platform_name,",
        "        'precision': precision,",
        "        'seed': args.seed,",
        "        'resumed': resumed_run,",
        "        'start_time_utc': start_utc,",
        "        'end_time_utc': end_utc,",
        "    }",
        "    run_json_path = out_dir / 'run.json'",
        "    run_json_path.write_text(json.dumps(run_meta, indent=2) + '\\n', encoding='utf-8')",
        '    print(f"Done. Outputs written to {out_dir}")',
        "",
        "",
        "if __name__ == '__main__':",
        "    main()",
        "",
    ])

    return script_filename, "\n".join(lines)


def _plan_stage(stage: Stage, filename: str) -> dict[str, Any]:
    """Validate stage step counts and extract Pint-converted base-unit floats."""
    plan: dict[str, Any] = {
        "stage_type": stage.stage_type,
        "name": stage.name,
        "line": stage.loc.line,
    }
    if stage.stage_type == "MINIMIZE":
        plan["max_iterations"] = int(stage.args.get("max_iterations", 5000))
        return plan

    temp_q: QuantityValue = stage.args["temperature"]
    dur_q: QuantityValue = stage.args["duration"]
    dt_q: QuantityValue = stage.args["timestep"]

    plan["temp_q"] = temp_q
    plan["temp_k"] = float(temp_q.to("kelvin").magnitude)
    plan["dt_q"] = dt_q
    plan["dt_ps"] = float(dt_q.to("ps").magnitude)
    plan["n_steps"] = _whole_step_count(dur_q, dt_q, "duration", filename)
    plan["dur_q"] = dur_q

    if stage.stage_type in ("EQUILIBRATE_NPT", "PRODUCE") and stage.args.get("pressure") is not None:
        press_q: QuantityValue = stage.args["pressure"]
        plan["press_q"] = press_q
        plan["press_bar"] = float(press_q.to("bar").magnitude)
    else:
        plan["press_q"] = None
        plan["press_bar"] = None

    if stage.stage_type == "PRODUCE":
        save_q: QuantityValue = stage.args["save_every"]
        plan["save_q"] = save_q
        plan["save_steps"] = _whole_step_count(save_q, dt_q, "save_every", filename)

        ckpt_q: QuantityValue | None = stage.args.get("checkpoint_every")
        if ckpt_q is not None:
            plan["ckpt_q"] = ckpt_q
            plan["ckpt_steps"] = _whole_step_count(ckpt_q, dt_q, "checkpoint_every", filename)
        else:
            # Default 1 ns = 1000.0 ps
            default_ckpt_ps = 1000.0
            ratio = default_ckpt_ps / plan["dt_ps"]
            nearest = round(ratio)
            if nearest < 1 or not math.isclose(ratio, nearest, rel_tol=1e-6, abs_tol=1e-9):
                raise MDSLCompileError(
                    f"Default 'checkpoint_every' (1 ns) must be a whole multiple of 'timestep' "
                    f"({dt_q.magnitude} {dt_q.unit}); got ratio {ratio:.6g}",
                    filename,
                    dt_q.loc.line,
                    dt_q.loc.column,
                )
            plan["ckpt_q"] = None
            plan["ckpt_steps"] = int(nearest)

    return plan


def _emit_stage_block(idx: int, plan: dict[str, Any]) -> list[str]:
    """Emit Python lines for one simulation stage."""
    stype = plan["stage_type"]
    line_no = plan["line"]

    if stype == "MINIMIZE":
        max_iter = plan["max_iterations"]
        return [
            f"    # Stage 6.{idx}: MINIMIZE (from .mdsl line {line_no})",
            "    if not args.resume or not (out_dir / 'checkpoint_state.xml').is_file():",
            f"        print('Running MINIMIZE (max_iterations={max_iter})...')",
            f"        simulation.minimizeEnergy(maxIterations={max_iter})",
            "        min_state = simulation.context.getState(getPositions=True)",
            "        with (out_dir / 'minimized.pdb').open('w', encoding='utf-8', newline='\\n') as f:",
            "            app.PDBFile.writeFile(simulation.topology, min_state.getPositions(), f)",
        ]

    temp_val = repr(plan["temp_k"])
    temp_cmt = _orig_comment(plan["temp_q"], "K")
    dt_val = repr(plan["dt_ps"])
    dt_cmt = _orig_comment(plan["dt_q"], "ps")
    n_steps = plan["n_steps"]

    if stype == "EQUILIBRATE_NVT":
        return [
            f"    # Stage 6.{idx}: EQUILIBRATE NVT (from .mdsl line {line_no})",
            "    if not args.resume or not (out_dir / 'checkpoint_state.xml').is_file():",
            f"        print('Running EQUILIBRATE NVT ({n_steps} steps)...')",
            "        nvt_state = simulation.context.getState(getPositions=True, getVelocities=True)",
            "        integrator = openmm.LangevinMiddleIntegrator(",
            f"            {temp_val} * unit.kelvin,{temp_cmt}",
            f"            {DEFAULT_FRICTION_PER_PS!r} / unit.picosecond,",
            f"            {dt_val} * unit.picosecond,{dt_cmt}",
            "        )",
            "        integrator.setRandomNumberSeed(args.seed)",
            "        simulation = app.Simulation(topology, system, integrator, platform)",
            "        simulation.context.setPositions(nvt_state.getPositions())",
            f"        simulation.context.setVelocitiesToTemperature({temp_val} * unit.kelvin, args.seed)",
            "        simulation.reporters.append(app.StateDataReporter(",
            "            str(out_dir / 'equil_nvt.csv'),",
            f"            max(1, {n_steps} // 10),",
            "            step=True, potentialEnergy=True, kineticEnergy=True, temperature=True, speed=True,",
            "        ))",
            f"        simulation.step({n_steps})",
        ]

    if stype == "EQUILIBRATE_NPT":
        press_val = repr(plan["press_bar"])
        press_cmt = _orig_comment(plan["press_q"], "bar")
        return [
            f"    # Stage 6.{idx}: EQUILIBRATE NPT (from .mdsl line {line_no})",
            "    if not args.resume or not (out_dir / 'checkpoint_state.xml').is_file():",
            f"        print('Running EQUILIBRATE NPT ({n_steps} steps)...')",
            "        npt_state = simulation.context.getState(getPositions=True, getVelocities=True)",
            "        system.addForce(openmm.MonteCarloBarostat(",
            f"            {press_val} * unit.bar,{press_cmt}",
            f"            {temp_val} * unit.kelvin,{temp_cmt}",
            f"            {DEFAULT_BAROSTAT_INTERVAL},",
            "        ))",
            "        barostat_added = True",
            "        integrator = openmm.LangevinMiddleIntegrator(",
            f"            {temp_val} * unit.kelvin,{temp_cmt}",
            f"            {DEFAULT_FRICTION_PER_PS!r} / unit.picosecond,",
            f"            {dt_val} * unit.picosecond,{dt_cmt}",
            "        )",
            "        integrator.setRandomNumberSeed(args.seed)",
            "        simulation = app.Simulation(topology, system, integrator, platform)",
            "        simulation.context.setPositions(npt_state.getPositions())",
            "        simulation.context.setVelocities(npt_state.getVelocities())",
            "        simulation.reporters.append(app.StateDataReporter(",
            "            str(out_dir / 'equil_npt.csv'),",
            f"            max(1, {n_steps} // 10),",
            "            step=True, potentialEnergy=True, kineticEnergy=True, temperature=True, density=True, speed=True,",
            "        ))",
            f"        simulation.step({n_steps})",
        ]

    # PRODUCE
    save_steps = plan["save_steps"]
    ckpt_steps = plan["ckpt_steps"]
    has_press = plan["press_bar"] is not None
    out: list[str] = [
        f"    # Stage 6.{idx}: PRODUCE (from .mdsl line {line_no})",
        "    prod_state = simulation.context.getState(getPositions=True, getVelocities=True)",
    ]
    if has_press:
        press_val = repr(plan["press_bar"])
        press_cmt = _orig_comment(plan["press_q"], "bar")
        out.extend([
            "    if barostat_added:",
            "        for i in range(system.getNumForces() - 1, -1, -1):",
            "            if isinstance(system.getForce(i), openmm.MonteCarloBarostat):",
            "                system.removeForce(i)",
            "    system.addForce(openmm.MonteCarloBarostat(",
            f"        {press_val} * unit.bar,{press_cmt}",
            f"        {temp_val} * unit.kelvin,{temp_cmt}",
            f"        {DEFAULT_BAROSTAT_INTERVAL},",
            "    ))",
            "    barostat_added = True",
        ])
    else:
        out.extend([
            "    # PRODUCE without pressure runs at constant volume (NVT)",
            "    if barostat_added:",
            "        for i in range(system.getNumForces() - 1, -1, -1):",
            "            if isinstance(system.getForce(i), openmm.MonteCarloBarostat):",
            "                system.removeForce(i)",
            "        barostat_added = False",
        ])

    out.extend([
        "    integrator = openmm.LangevinMiddleIntegrator(",
        f"        {temp_val} * unit.kelvin,{temp_cmt}",
        f"        {DEFAULT_FRICTION_PER_PS!r} / unit.picosecond,",
        f"        {dt_val} * unit.picosecond,{dt_cmt}",
        "    )",
        "    integrator.setRandomNumberSeed(args.seed)",
        "    simulation = app.Simulation(topology, system, integrator, platform)",
        "    ckpt_xml = out_dir / 'checkpoint_state.xml'",
        "    ckpt_meta = out_dir / 'checkpoint_meta.json'",
        f"    total_prod_steps = {n_steps}",
        "    steps_done = 0",
        "    append_mode = False",
        "    if args.resume and ckpt_xml.is_file() and ckpt_meta.is_file():",
        "        meta = json.loads(ckpt_meta.read_text(encoding='utf-8'))",
        "        steps_done = int(meta.get('completed_steps', 0))",
        "        resumed_run = True",
        "        append_mode = True",
        "        print(",
        "            f'Resuming PRODUCE from step {steps_done}/{total_prod_steps} using checkpoint_state.xml. '",
        "            'Note: XML state reload does not preserve RNG internal state, so a resumed run may not be bit-identical.'",
        "        )",
        "        simulation.loadState(str(ckpt_xml))",
        "    else:",
        "        simulation.context.setPositions(prod_state.getPositions())",
        "        simulation.context.setVelocities(prod_state.getVelocities())",
        f"        print(f'Running PRODUCE ({{total_prod_steps}} steps, save_every={save_steps}, checkpoint_every={ckpt_steps})...')",
        "    simulation.reporters.append(app.DCDReporter(str(out_dir / 'production.dcd'), "
        f"{save_steps}, append=append_mode))",
        "    simulation.reporters.append(app.StateDataReporter(",
        "        str(out_dir / 'production.csv'),",
        f"        {save_steps},",
        "        step=True, time=True, potentialEnergy=True, kineticEnergy=True, temperature=True, speed=True,",
        "        append=append_mode,",
        "    ))",
        f"    ckpt_chunk = {ckpt_steps}",
        "    while steps_done < total_prod_steps:",
        "        chunk = min(ckpt_chunk, total_prod_steps - steps_done)",
        "        simulation.step(chunk)",
        "        steps_done += chunk",
        "        simulation.saveState(str(ckpt_xml))",
        "        ckpt_meta.write_text(",
        "            json.dumps({'completed_steps': steps_done, 'total_steps': total_prod_steps, 'seed': args.seed}, indent=2) + '\\n',",
        "            encoding='utf-8',",
        "        )",
    ])
    return out


def compile_file(
    source_path: Path,
    output_dir: Path | None = None,
    target_override: str | None = None,
) -> Path:
    """Read, validate, lint, and emit a standalone local script for an .mdsl file."""
    from mdsl.parser import read_source_file

    content = read_source_file(source_path)
    program = analyze_source(content, filename=source_path)
    script_name, script_src = emit_local_script(
        program,
        source_text=content,
        filename=source_path,
        target_override=target_override,
    )
    out_root = output_dir if output_dir is not None else Path.cwd()
    out_root.mkdir(parents=True, exist_ok=True)
    out_path = out_root / script_name
    out_path.write_text(script_src, encoding="utf-8", newline="\n")
    return out_path
