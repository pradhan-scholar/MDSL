"""Tests for MDSL CLI and Provenance generator."""

import hashlib
import json
from pathlib import Path

from typer.testing import CliRunner

from mdsl.cli import app
from mdsl.provenance import write_provenance_file

runner = CliRunner()

SAMPLE_MDSL = """SYSTEM test_sys {
    PROTEIN "target.pdb"
    LIGAND "ligand.sdf"
    FORCEFIELD amber14
}

TARGET local

PREPARE {
    protonate(ph=7.0)
    parametrize_ligand(charges="nagl")
    solvate(padding=1.0 nm, water="tip3p")
    add_ions(salt="NaCl", concentration=0.15 mol/L)
}

PROTOCOL standard_binding {
    MINIMIZE(max_iterations=5000)
    EQUILIBRATE NVT(temperature=300 K, duration=100 ps, timestep=2 fs)
    EQUILIBRATE NPT(temperature=300 K, pressure=1 bar, duration=200 ps, timestep=2 fs)
    PRODUCE(temperature=300 K, pressure=1 bar, duration=100 ns, timestep=2 fs, save_every=10 ps)
}

SELECT receptor = "protein"
SELECT ligand   = "resname LIG"
SELECT backbone = "protein and name CA"
SELECT pocket   = "protein and around 4.5 resname LIG"

WINDOW 50 ns TO 100 ns STRIDE 100 ps

COMPUTE bb_rmsd = rmsd(target=backbone, ref="frame_0") BLOCK_AVG 5
COMPUTE hbonds  = hbond_occupancy(donor=pocket, acceptor=ligand, dist_cutoff=0.35 nm, angle_cutoff=135 deg)

VISUALIZE PYMOL TO "results/pocket.pml" {
    HIGHLIGHT pocket STYLE sticks
    SHOW_HBONDS hbonds MIN_OCCUPANCY 0.30
    LABELS OFF
}

EXPORT "results/audit" FORMAT [CSV, PROVENANCE]
"""


def test_cli_help() -> None:
    """mdsl --help lists check, lint, compile, run, provenance."""
    result = runner.invoke(app, ["--help"])
    assert result.exit_code == 0
    help_text = result.stdout
    assert "check" in help_text
    assert "lint" in help_text
    assert "compile" in help_text
    assert "run" in help_text
    assert "provenance" in help_text


def test_cli_compile_not_implemented(tmp_path: Path) -> None:
    """mdsl compile prints 'not implemented in M1' and exits non-zero."""
    f = tmp_path / "test.mdsl"
    f.write_text(SAMPLE_MDSL, encoding="utf-8")

    result = runner.invoke(app, ["compile", str(f)])
    assert result.exit_code != 0
    assert "not implemented in M1" in (result.stderr + result.stdout)


def test_cli_run_not_implemented(tmp_path: Path) -> None:
    """mdsl run prints 'not implemented in M1' and exits non-zero."""
    f = tmp_path / "test.mdsl"
    f.write_text(SAMPLE_MDSL, encoding="utf-8")

    result = runner.invoke(app, ["run", str(f)])
    assert result.exit_code != 0
    assert "not implemented in M1" in (result.stderr + result.stdout)


def test_cli_check_success_and_failure(tmp_path: Path) -> None:
    """mdsl check exits 0 on valid protocol and non-zero on syntax/semantic error."""
    good_file = tmp_path / "good.mdsl"
    good_file.write_text(SAMPLE_MDSL, encoding="utf-8")

    result = runner.invoke(app, ["check", str(good_file)])
    assert result.exit_code == 0
    assert "passed syntactic and semantic validation" in result.stdout

    bad_file = tmp_path / "bad.mdsl"
    bad_file.write_text("TARGET\n", encoding="utf-8")

    result_bad = runner.invoke(app, ["check", str(bad_file)])
    assert result_bad.exit_code != 0
    assert "Error" in (result_bad.stderr + result_bad.stdout)


def test_cli_lint_list_rules() -> None:
    """mdsl lint --list-rules prints all rules and deferred reasons."""
    result = runner.invoke(app, ["lint", "--list-rules"])
    assert result.exit_code == 0
    out = result.stdout
    assert "PL-001" in out
    assert "PL-005" in out
    assert "PL-011" in out
    assert "deferred" in out.lower()


def test_cli_lint_execution(tmp_path: Path) -> None:
    """mdsl lint evaluates file diagnostics."""
    good_file = tmp_path / "good.mdsl"
    good_file.write_text(SAMPLE_MDSL, encoding="utf-8")

    result = runner.invoke(app, ["lint", str(good_file)])
    # Good file has no errors (may have advisory info/warnings)
    assert result.exit_code == 0

    bad_file = tmp_path / "bad_error.mdsl"
    bad_file.write_text("""SYSTEM s { PROTEIN "p.pdb" }
PROTOCOL p {
    MINIMIZE()
    EQUILIBRATE NVT(temperature=300 K, duration=100 ps, timestep=4 fs, constraints="none", hmr=false)
}
""", encoding="utf-8")

    result_bad = runner.invoke(app, ["lint", str(bad_file)])
    assert result_bad.exit_code != 0
    assert "PL-002" in (result_bad.stdout + result_bad.stderr)


def test_provenance_generation_and_integrity(tmp_path: Path) -> None:
    """Provenance generator creates JSON sidecar matching SHA-256 with no credentials."""
    f = tmp_path / "test.mdsl"
    f.write_text(SAMPLE_MDSL, encoding="utf-8")

    # Generate via library
    out_json = write_provenance_file(f)
    assert out_json.is_file()

    # Verify SHA-256 matches independent computation
    with f.open("rb") as src_f:
        expected_sha = hashlib.sha256(src_f.read()).hexdigest()

    with out_json.open("r", encoding="utf-8") as jf:
        data = json.load(jf)

    assert data["source"]["sha256"] == expected_sha
    assert data["protocol"]["forcefield"] == "amber14"
    assert data["protocol"]["charge_model"] == "nagl"
    assert "password" not in json.dumps(data).lower()
    assert "token" not in json.dumps(data).lower()
    assert "secret" not in json.dumps(data).lower()

    # Generate via CLI
    cli_out = tmp_path / "cli.provenance.json"
    result = runner.invoke(app, ["provenance", str(f), "--output", str(cli_out)])
    assert result.exit_code == 0
    assert cli_out.is_file()
