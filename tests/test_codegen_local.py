"""Unit tests for M2a local codegen, prepare capability checks, and CLI commands.

These tests require NO OpenMM or PDBFixer installation and run in CI on Windows and Linux.
"""

from __future__ import annotations

import ast
import math
import re
import sys
from pathlib import Path

import pytest
from typer.testing import CliRunner

from mdsl.cli import app
from mdsl.codegen_local import MDSLCompileError, compile_file, emit_local_script
from mdsl.prepare import PackageStatus, check_run_stack, get_doctor_report
from mdsl.semantics import analyze_source

runner = CliRunner()

MINIMAL_MDSL = """\
SYSTEM prot_sys {
    PROTEIN "inputs/prot.pdb"
    FORCEFIELD amber14
}

TARGET local

PREPARE {
    protonate(ph=7.0)
    solvate(padding=1.0 nm, water="tip3p")
    add_ions(salt="NaCl", concentration=0.15 mol/L)
}

PROTOCOL p1 {
    MINIMIZE(max_iterations=500)
    EQUILIBRATE NVT(temperature=300 K, duration=1 ps, timestep=2 fs)
    EQUILIBRATE NPT(temperature=300 K, pressure=1 bar, duration=1 ps, timestep=2 fs)
    PRODUCE(temperature=300 K, pressure=1 bar, duration=2 ps, timestep=2 fs, save_every=0.5 ps, checkpoint_every=1 ps)
}
"""


def test_golden_snapshot_minimal_protein(tmp_path: Path) -> None:
    """Emitted script for examples/minimal_protein.mdsl matches the stored golden file."""
    example = Path("examples/minimal_protein.mdsl")
    golden = Path("tests/golden/crambin_min_quick_smoke_local.py")
    assert golden.is_file()

    out_path = compile_file(example, output_dir=tmp_path)
    assert out_path.name == golden.name
    actual = out_path.read_bytes()
    expected = golden.read_bytes()
    assert actual == expected
    ast.parse(actual.decode("utf-8"))


def test_compile_deterministic_and_no_openmm_import(tmp_path: Path) -> None:
    """compile_file is byte-deterministic and never imports openmm or pdbfixer."""
    src = tmp_path / "p.mdsl"
    src.write_text(MINIMAL_MDSL, encoding="utf-8")

    out1 = tmp_path / "d1"
    out2 = tmp_path / "d2"
    p1 = compile_file(src, output_dir=out1)
    p2 = compile_file(src, output_dir=out2)

    assert p1.read_bytes() == p2.read_bytes()
    assert "openmm" not in sys.modules
    assert "pdbfixer" not in sys.modules


def test_unit_conversions_in_emitted_script() -> None:
    """Pint-converted floats in emitted script match expected OpenMM base units within tolerance."""
    mdsl_text = """\
SYSTEM unit_sys {
    PROTEIN "prot.pdb"
    FORCEFIELD amber14
}
TARGET local
PREPARE {
    protonate(ph=7.0)
    solvate(padding=10 A, water="tip3p")
    add_ions(salt="NaCl", concentration=0.15 mol/L)
}
PROTOCOL p_units {
    MINIMIZE(max_iterations=100, cutoff=10 A, constraints="all_bonds", hmr=true)
    EQUILIBRATE NVT(temperature=27 degC, duration=2000 fs, timestep=2 fs)
    PRODUCE(temperature=27 degC, duration=4000 fs, timestep=2 fs, save_every=1000 fs, checkpoint_every=2000 fs)
}
"""
    prog = analyze_source(mdsl_text)
    _, script = emit_local_script(prog, mdsl_text)
    ast.parse(script)

    # 10 A -> 1.0 nm (within tolerance), 27 degC -> 300.15 K
    m_cut = re.search(r"cutoff_nm = ([0-9.eE+-]+)", script)
    assert m_cut is not None
    assert math.isclose(float(m_cut.group(1)), 1.0, rel_tol=1e-9)

    assert "300.15" in script  # 27 degC -> 300.15 K
    assert "app.AllBonds" in script
    assert "3.0 * unit.amu" in script
    # Constant-volume PRODUCE (pressure omitted) has comment and no barostat added in PRODUCE
    assert "PRODUCE without pressure runs at constant volume (NVT)" in script


def test_hostile_strings_no_injection() -> None:
    """Hostile paths with quotes, spaces, backslashes, and non-ASCII do not break AST or inject code."""
    hostile_path = r"inputs/my 'protein' dir\prot_α.pdb"
    mdsl_text = f"""\
SYSTEM s_hostile {{
    PROTEIN "{hostile_path}"
    FORCEFIELD amber14
}}
TARGET local
PREPARE {{
    protonate()
    solvate()
}}
PROTOCOL p {{
    MINIMIZE()
    EQUILIBRATE NVT(temperature=300 K, duration=1 ps, timestep=2 fs)
    PRODUCE(temperature=300 K, duration=1 ps, timestep=2 fs, save_every=0.5 ps, checkpoint_every=0.5 ps)
}}
"""
    prog = analyze_source(mdsl_text)
    _, script = emit_local_script(prog, mdsl_text)
    ast.parse(script)
    assert "eval(" not in script
    assert "exec(" not in script
    assert "os.system(" not in script
    assert f"PROTEIN_PATH = {hostile_path!r}" in script


def test_water_tip3p_maps_to_amber14_tip3p_xml() -> None:
    """Dedicated unit test: water='tip3p' maps specifically to amber14/tip3p.xml (not tip3pfb)."""
    prog = analyze_source(MINIMAL_MDSL)
    _, script = emit_local_script(prog, MINIMAL_MDSL)
    assert "amber14/tip3p.xml" in script
    assert "amber14/tip3pfb.xml" not in script
    assert "model='tip3p'" in script


def test_water_tip3pfb_maps_to_amber14_tip3pfb_xml() -> None:
    """water='tip3pfb' maps to amber14/tip3pfb.xml."""
    text = MINIMAL_MDSL.replace('water="tip3p"', 'water="tip3pfb"')
    prog = analyze_source(text)
    _, script = emit_local_script(prog, text)
    assert "amber14/tip3pfb.xml" in script
    assert "model='tip3pfb'" in script


@pytest.mark.parametrize(
    ("mutator", "expected_msg"),
    [
        (lambda s: s.replace('FORCEFIELD amber14', 'LIGAND "lig.sdf"\n    FORCEFIELD amber14'), "LIGAND is not supported"),
        (lambda s: s.replace("protonate(ph=7.0)", 'protonate(ph=7.0)\n    parametrize_ligand(charges="nagl")'), "parametrize_ligand"),
        (lambda s: s.replace('water="tip3p"', 'water="spc"'), "Water model 'spc' is not supported"),
        (lambda s: s.replace('salt="NaCl"', 'salt="MgCl2"'), "Salt 'MgCl2' is not supported"),
        (lambda s: s.replace("TARGET local\n", ""), "No TARGET specified"),
        (lambda s: s.replace("TARGET local", "TARGET kaggle"), "Kaggle target is not implemented until M3"),
        (lambda s: s + "\nPROTOCOL p2 {\n    MINIMIZE()\n}\n", "exactly one PROTOCOL block, found 2"),
        (lambda s: s.split("PROTOCOL")[0], "exactly one PROTOCOL block, found 0"),
        (lambda s: s + '\nSELECT bb = "protein"\nCOMPUTE r = rmsd(target=bb)\n', "COMPUTE analysis observables are not supported"),
        (lambda s: s + '\nEXPORT "out" FORMAT [CSV]\n', "EXPORT is not supported"),
        (lambda s: s.replace("MINIMIZE(max_iterations=500)\n", ""), "PL-001"),
        (lambda s: s.replace("duration=1 ps, timestep=2 fs", "duration=1.001 ps, timestep=2 fs"), "whole multiple"),
        (lambda s: s.replace("save_every=0.5 ps", "save_every=0.501 ps"), "whole multiple"),
        (lambda s: s.replace("checkpoint_every=1 ps", "checkpoint_every=1.001 ps"), "whole multiple"),
    ],
)
def test_compile_rejects_unsupported_and_invalid(mutator: object, expected_msg: str) -> None:
    """Silent-ignore ban, D1/D2/D3 gates, and non-integer step counts fail with MDSLCompileError."""
    text = mutator(MINIMAL_MDSL)  # type: ignore[operator]
    prog = analyze_source(text)
    with pytest.raises(MDSLCompileError, match=expected_msg):
        emit_local_script(prog, text)


def test_cli_compile_success_and_reference_file(tmp_path: Path) -> None:
    """mdsl compile succeeds on minimal_protein.mdsl and reports M3/M2b messages on reference.mdsl."""
    res_ok = runner.invoke(app, ["compile", "examples/minimal_protein.mdsl", "--output-dir", str(tmp_path)])
    assert res_ok.exit_code == 0
    assert (tmp_path / "crambin_min_quick_smoke_local.py").is_file()

    # reference.mdsl has TARGET kaggle
    res_kag = runner.invoke(app, ["compile", "examples/reference.mdsl", "--output-dir", str(tmp_path)])
    assert res_kag.exit_code != 0
    assert "Kaggle target is not implemented until M3" in " ".join((res_kag.stderr + res_kag.stdout).split())

    # reference.mdsl with --target local hits LIGAND unsupported in M2a
    res_loc = runner.invoke(app, ["compile", "examples/reference.mdsl", "--target", "local", "--output-dir", str(tmp_path)])
    assert res_loc.exit_code != 0
    assert "LIGAND is not supported" in (res_loc.stderr + res_loc.stdout)


def test_cli_run_missing_openmm_no_traceback(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """With OpenMM missing, mdsl run prints missing package + install hint, exits non-zero, no traceback."""
    pdb = tmp_path / "prot.pdb"
    pdb.write_text("ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\nEND\n", encoding="utf-8")
    mdsl_file = tmp_path / "run_test.mdsl"
    mdsl_file.write_text(MINIMAL_MDSL.replace("inputs/prot.pdb", str(pdb).replace("\\", "/")), encoding="utf-8")

    monkeypatch.setattr(
        "mdsl.cli.check_run_stack",
        lambda: (False, ["Package 'openmm' is not installed."], "See docs/install.md"),
    )
    res = runner.invoke(app, ["run", str(mdsl_file), "--output-dir", str(tmp_path)])
    assert res.exit_code != 0
    combined = res.stderr + res.stdout
    assert "openmm" in combined
    assert "docs/install.md" in combined
    assert "Traceback" not in combined


def test_cli_doctor_runs_cleanly(monkeypatch: pytest.MonkeyPatch) -> None:
    """mdsl doctor prints Python, packages, and M2a stage readiness without crashing."""
    res = runner.invoke(app, ["doctor"])
    assert res.exit_code == 0
    assert "Python:" in res.stdout
    assert "M2a Stage Readiness" in res.stdout

    # Also exercise check_run_stack and get_doctor_report directly
    ok, issues, hint = check_run_stack()
    assert isinstance(ok, bool)
    assert isinstance(issues, list)
    assert "docs/install.md" in hint
    rep = get_doctor_report()
    assert len(rep.packages) >= 7
    assert isinstance(rep.packages[0], PackageStatus)
