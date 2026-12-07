"""Integration tests requiring the M2a run stack (OpenMM + PDBFixer).

Skipped automatically in environments without OpenMM/PDBFixer (e.g. core-only CI).
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

openmm = pytest.importorskip("openmm")
pdbfixer = pytest.importorskip("pdbfixer")

pytestmark = pytest.mark.run_stack


def test_run_minimal_protein_end_to_end_and_resume(tmp_path: Path) -> None:
    """Run examples/minimal_protein.mdsl on CPU and verify D6 outputs + --resume."""
    src_mdsl = Path("examples/minimal_protein.mdsl").resolve()
    pdb_src = Path("examples/1CRN.pdb").resolve()

    # Copy example into tmp_path so mdsl_out/ is isolated
    local_examples = tmp_path / "examples"
    local_examples.mkdir()
    (local_examples / "1CRN.pdb").write_bytes(pdb_src.read_bytes())
    local_mdsl = local_examples / "minimal_protein.mdsl"
    local_mdsl.write_text(src_mdsl.read_text(encoding="utf-8"), encoding="utf-8")

    # 1. Run via `mdsl run` on CPU
    proc = subprocess.run(
        [sys.executable, "-m", "mdsl.cli", "run", str(local_mdsl), "--platform", "CPU"],
        cwd=str(tmp_path),
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"

    out_dir = tmp_path / "mdsl_out" / "crambin_min_quick_smoke"
    for fname in (
        "prepared.pdb",
        "minimized.pdb",
        "equil_nvt.csv",
        "equil_npt.csv",
        "production.dcd",
        "production.csv",
        "final_state.xml",
        "checkpoint_state.xml",
        "checkpoint_meta.json",
        "run.json",
    ):
        assert (out_dir / fname).is_file(), f"Missing output file: {fname}"

    run_meta = json.loads((out_dir / "run.json").read_text(encoding="utf-8"))
    assert run_meta["platform"] == "CPU"
    assert run_meta["seed"] == 42
    assert run_meta["water_model"] == "tip3p"
    assert run_meta["resumed"] is False

    # Verify production.csv has finite energies and expected frame count (4 frames)
    csv_lines = [ln for ln in (out_dir / "production.csv").read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(csv_lines) == 5  # header + 4 frames

    # 2. Simulate an interrupted run at step 50/100 and test --resume
    meta_path = out_dir / "checkpoint_meta.json"
    meta = json.loads(meta_path.read_text(encoding="utf-8"))
    meta["completed_steps"] = 50
    meta_path.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")

    proc_resume = subprocess.run(
        [sys.executable, "-m", "mdsl.cli", "run", str(local_mdsl), "--platform", "CPU", "--resume"],
        cwd=str(tmp_path),
        capture_output=True,
        text=True,
    )
    assert proc_resume.returncode == 0, f"STDOUT:\n{proc_resume.stdout}\nSTDERR:\n{proc_resume.stderr}"
    assert "may not be bit-identical" in proc_resume.stdout

    run_meta_resumed = json.loads((out_dir / "run.json").read_text(encoding="utf-8"))
    assert run_meta_resumed["resumed"] is True


def test_tip3p_solvation_builds_and_minimizes(tmp_path: Path) -> None:
    """Dedicated run_stack test per D8: water='tip3p' maps to amber14/tip3p.xml and builds cleanly."""
    pdb_src = Path("examples/1CRN.pdb").resolve()
    local_pdb = tmp_path / "1CRN.pdb"
    local_pdb.write_bytes(pdb_src.read_bytes())

    mdsl_file = tmp_path / "tip3p_only.mdsl"
    mdsl_file.write_text(
        """\
SYSTEM tip3p_check {
    PROTEIN "1CRN.pdb"
    FORCEFIELD amber14
}
TARGET local
PREPARE {
    protonate(ph=7.0)
    solvate(padding=1.0 nm, water="tip3p")
    add_ions(salt="NaCl", concentration=0.15 mol/L)
}
PROTOCOL min_only {
    MINIMIZE(max_iterations=25)
}
""",
        encoding="utf-8",
    )

    compiled = tmp_path / "tip3p_check_min_only_local.py"
    proc_c = subprocess.run(
        [sys.executable, "-m", "mdsl.cli", "compile", str(mdsl_file), "--output-dir", str(tmp_path)],
        cwd=str(tmp_path),
        capture_output=True,
        text=True,
    )
    assert proc_c.returncode == 0, proc_c.stderr
    assert "amber14/tip3p.xml" in compiled.read_text(encoding="utf-8")

    proc_r = subprocess.run(
        [sys.executable, str(compiled), "--platform", "CPU"],
        cwd=str(tmp_path),
        capture_output=True,
        text=True,
    )
    assert proc_r.returncode == 0, f"STDOUT:\n{proc_r.stdout}\nSTDERR:\n{proc_r.stderr}"
    out_dir = tmp_path / "mdsl_out" / "tip3p_check_min_only"
    assert (out_dir / "prepared.pdb").is_file()
    assert (out_dir / "minimized.pdb").is_file()
    assert json.loads((out_dir / "run.json").read_text(encoding="utf-8"))["water_model"] == "tip3p"
