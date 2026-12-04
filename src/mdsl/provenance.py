"""Provenance audit sidecar generator for MDSL."""

from __future__ import annotations

import hashlib
import importlib.metadata
import json
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import mdsl
from mdsl.semantics import MDSLProgram, QuantityValue, analyze_source


def compute_sha256(file_path: Path) -> str:
    """Compute the SHA-256 hex digest of a file with byte-exact hashing."""
    hasher = hashlib.sha256()
    with file_path.open("rb") as f:
        while chunk := f.read(65536):
            hasher.update(chunk)
    return hasher.hexdigest()


def _get_lib_version(name: str) -> str:
    """Return the installed version of a library, or 'unknown'."""
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return "unknown"


def _serialize_value(val: Any) -> Any:
    if isinstance(val, QuantityValue):
        return f"{val.magnitude} {val.unit}"
    if isinstance(val, (int, float, bool, str)):
        return val
    if val is None:
        return None
    return str(val)


def _quantity_to_kelvin_str(val: QuantityValue) -> str:
    """Return temperature as a kelvin string (Section 6.7 item 7)."""
    try:
        k = val.pint_quantity.to("kelvin").magnitude
        return f"{k} K"
    except Exception:
        return str(_serialize_value(val))


def _resolved_entry(val: Any, explicit: bool) -> dict[str, Any]:
    """Build a provenance entry with uniform 'source' key (Section 6.7 item 7)."""
    return {
        "value": _serialize_value(val),
        "source": "explicit" if explicit else "default",
    }


def build_provenance_record(
    source_path: Path,
    program: MDSLProgram,
    cwd: Path | None = None,
) -> dict[str, Any]:
    """Build the provenance dictionary for an MDSL script.

    Section 6.7 item 7 requirements:
    - source.path is relative to cwd, never absolute, never contains username.
    - Records versions of lark, pint, typer, rich.
    - Records resolved values with source "explicit" or "default".
    - Uniform key "source" everywhere.
    - Temperatures recorded in kelvin.
    """
    sha256_hash = compute_sha256(source_path)
    now_utc = datetime.now(timezone.utc).isoformat()

    # Relative path (Section 6.7 item 7: never absolute or containing username)
    cwd = cwd or Path.cwd()
    try:
        rel_path = source_path.resolve().relative_to(cwd.resolve())
        path_str = str(rel_path)
    except ValueError:
        # If not relative to cwd, use just the filename
        path_str = source_path.name

    # Extract forcefield and charge model if declared
    forcefield = program.system.forcefield if program.system else None
    charge_model = None
    for call in program.prepare_calls:
        if call.name == "parametrize_ligand":
            charge_model = call.args.get("charges")
            break

    # Build resolved stage parameters with provenance (explicit vs default)
    resolved_stages = []
    if program.protocol:
        from mdsl.semantics import STAGE_ARG_SPECS
        for stage in program.protocol.stages:
            specs = STAGE_ARG_SPECS.get(stage.stage_type, {})
            stage_dict: dict[str, Any] = {
                "stage": stage.name,
                "type": stage.stage_type,
                "parameters": {},
            }
            # Explicit args
            for k, v in stage.args.items():
                is_explicit = k in stage.arg_locs
                # Record temperature in kelvin
                if k == "temperature" and isinstance(v, QuantityValue):
                    stage_dict["parameters"][k] = {
                        "value": _quantity_to_kelvin_str(v),
                        "source": "explicit" if is_explicit else "default",
                    }
                else:
                    stage_dict["parameters"][k] = _resolved_entry(v, is_explicit)
            # Default args not supplied
            for param, spec in specs.items():
                if param not in stage.args and not spec.get("req", False):
                    default = spec.get("default")
                    stage_dict["parameters"][param] = _resolved_entry(default, False)
            stage_dict["loc"] = {
                "line": stage.loc.line,
                "column": stage.loc.column,
            }
            resolved_stages.append(stage_dict)

    # PREPARE calls with resolved values
    resolved_prepare = []
    if program.prepare_calls:
        from mdsl.semantics import PREPARE_FUNC_SPECS
        for call in program.prepare_calls:
            specs = PREPARE_FUNC_SPECS.get(call.name, {})
            call_dict: dict[str, Any] = {"call": call.name, "arguments": {}}
            for aname, val in call.args.items():
                is_explicit = aname in call.arg_locs
                call_dict["arguments"][aname] = _resolved_entry(val, is_explicit)
            for param, spec in specs.items():
                if param not in call.args and not spec.get("req", False):
                    call_dict["arguments"][param] = _resolved_entry(spec.get("default"), False)
            resolved_prepare.append(call_dict)

    # COMPUTE statements with resolved values
    resolved_computes = []
    if program.computes:
        from mdsl.semantics import COMPUTE_FUNC_SPECS
        for cname, cstmt in program.computes.items():
            specs = COMPUTE_FUNC_SPECS.get(cstmt.call.name, {})
            c_dict: dict[str, Any] = {
                "name": cname,
                "function": cstmt.call.name,
                "arguments": {},
                "block_avg": cstmt.block_avg,
            }
            for aname, val in cstmt.call.args.items():
                is_explicit = aname in cstmt.call.arg_locs
                c_dict["arguments"][aname] = _resolved_entry(val, is_explicit)
            for param, spec in specs.items():
                if param not in cstmt.call.args and not spec.get("req", False):
                    c_dict["arguments"][param] = _resolved_entry(spec.get("default"), False)
            resolved_computes.append(c_dict)

    # WINDOW resolved values
    window_dict: dict[str, Any] | None = None
    if program.window:
        w = program.window
        window_dict = {
            "start": {"value": f"{w.start.magnitude} {w.start.unit}", "source": "explicit"},
            "end": {"value": f"{w.end.magnitude} {w.end.unit}", "source": "explicit"},
        }
        if w.stride is not None:
            window_dict["stride"] = {"value": f"{w.stride.magnitude} {w.stride.unit}", "source": "explicit"}

    # EXPORT resolved values
    resolved_exports = []
    for exp in program.exports:
        resolved_exports.append({
            "output_path": {"value": exp.output_path, "source": "explicit"},
            "formats": {"value": exp.formats, "source": "explicit"},
        })

    # Resolved system-wide parameters with uniform 'source' key
    effective_params_dict: dict[str, Any] = {}
    if program.effective_params:
        ep = program.effective_params
        is_default_cutoff = ep.cutoff.magnitude == 1.0 and ep.cutoff.unit == "nm"
        effective_params_dict = {
            "cutoff": _resolved_entry(_serialize_value(ep.cutoff), not is_default_cutoff),
            "constraints": _resolved_entry(ep.constraints, ep.constraints != "hbonds"),
            "hmr": _resolved_entry(ep.hmr, ep.hmr is not False),
        }

    record: dict[str, Any] = {
        "mdsl_provenance_version": "1.0",
        "created_at_utc": now_utc,
        "source": {
            "path": path_str,
            "name": source_path.name,
            "sha256": sha256_hash,
        },
        "environment": {
            "mdsl_version": mdsl.__version__,
            "python_version": sys.version.split()[0],
            "library_versions": {
                "lark": _get_lib_version("lark"),
                "pint": _get_lib_version("pint"),
                "typer": _get_lib_version("typer"),
                "rich": _get_lib_version("rich"),
            },
            "platform": {
                "system": platform.system(),
                "release": platform.release(),
                "machine": platform.machine(),
            },
        },
        "protocol": {
            "target": program.target.target if program.target else "local",
            "forcefield": forcefield,
            "charge_model": charge_model,
            "system_parameters": effective_params_dict,
            "stages": resolved_stages,
        },
        "prepare": resolved_prepare,
        "computes": resolved_computes,
        "window": window_dict,
        "exports": resolved_exports,
    }

    return record


def write_provenance_file(
    source_path: str | Path,
    output_path: str | Path | None = None,
    cwd: Path | None = None,
) -> Path:
    """Generate and write the *.provenance.json sidecar file."""
    src = Path(source_path)
    if not src.is_file():
        raise FileNotFoundError(f"Source file not found: {src}")

    from mdsl.parser import read_source_file
    content = read_source_file(src)
    program = analyze_source(content, filename=src)

    out = Path(output_path) if output_path else src.with_suffix(".provenance.json")
    record = build_provenance_record(src, program, cwd=cwd)

    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8") as f:
        json.dump(record, f, indent=2, ensure_ascii=False)

    return out

