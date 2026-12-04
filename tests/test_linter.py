"""Tests for MDSL Pre-Flight Physics Linter."""

from pathlib import Path

import pytest

from mdsl.linter import ALL_RULES, MissingInputFileError, lint_source

CLEAN_VALID_PROTOCOL = """SYSTEM valid_system {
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

PROTOCOL valid_proto {
    MINIMIZE(max_iterations=5000, cutoff=1.0 nm, constraints="hbonds", hmr=false)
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


def test_clean_protocol_no_errors() -> None:
    """A clean protocol produces no ERROR diagnostics."""
    diagnostics = lint_source(CLEAN_VALID_PROTOCOL, filename="clean.mdsl")
    errors = [d for d in diagnostics if d.severity == "ERROR"]
    assert len(errors) == 0


def test_rulebook_deferred_rules_listed() -> None:
    """PL-011 and PL-014 must be marked deferred with explicit reasons."""
    rules_dict = {r.rule_id: r for r in ALL_RULES}
    assert "PL-011" in rules_dict
    assert rules_dict["PL-011"].status == "deferred"
    assert rules_dict["PL-011"].deferred_reason is not None

    assert "PL-014" in rules_dict
    assert rules_dict["PL-014"].status == "deferred"
    assert rules_dict["PL-014"].deferred_reason is not None


def test_pl_001_trigger_and_clean() -> None:
    """PL-001 (ERROR): PRODUCE without prior MINIMIZE and NVT."""
    bad_code = """SYSTEM s { PROTEIN "p.pdb" }
PROTOCOL p {
    PRODUCE(temperature=300 K, duration=10 ns, timestep=2 fs, save_every=10 ps)
}
"""
    diags = lint_source(bad_code)
    pl_001 = [d for d in diags if d.rule_id == "PL-001"]
    assert len(pl_001) >= 1
    assert pl_001[0].severity == "ERROR"
    assert "MINIMIZE" in pl_001[0].message
    assert "Unrelaxed clashes" in pl_001[0].rationale
    assert pl_001[0].suggested_fix


def test_pl_002_trigger_and_clean() -> None:
    """PL-002 (ERROR): timestep > 2 fs without HMR or constrained X-H bonds."""
    bad_code = """SYSTEM s { PROTEIN "p.pdb" }
PROTOCOL p {
    MINIMIZE()
    EQUILIBRATE NVT(temperature=300 K, duration=100 ps, timestep=4 fs, constraints="none", hmr=false)
}
"""
    diags = lint_source(bad_code)
    pl_002 = [d for d in diags if d.rule_id == "PL-002"]
    assert len(pl_002) == 1
    assert pl_002[0].severity == "ERROR"
    assert "exceeds 2.0 fs" in pl_002[0].message

    # Clean with hmr=true
    clean_code = """SYSTEM s { PROTEIN "p.pdb" }
PROTOCOL p {
    MINIMIZE()
    EQUILIBRATE NVT(temperature=300 K, duration=100 ps, timestep=4 fs, constraints="none", hmr=true)
}
"""
    diags_clean = lint_source(clean_code)
    assert not any(d.rule_id == "PL-002" for d in diags_clean)


def test_pl_003_trigger_and_clean() -> None:
    """PL-003 (ERROR): WINDOW end exceeds duration or STRIDE finer than save_every."""
    bad_end_code = """SYSTEM s { PROTEIN "p.pdb" }
PROTOCOL p {
    MINIMIZE()
    EQUILIBRATE NVT(temperature=300 K, duration=100 ps, timestep=2 fs)
    PRODUCE(temperature=300 K, duration=10 ns, timestep=2 fs, save_every=10 ps)
}
SELECT a = "protein"
WINDOW 5 ns TO 15 ns
COMPUTE r = rmsd(target=a) BLOCK_AVG 2
"""
    diags = lint_source(bad_end_code)
    pl_003 = [d for d in diags if d.rule_id == "PL-003"]
    assert len(pl_003) == 1
    assert "exceeds trajectory duration" in pl_003[0].message

    bad_stride_code = """SYSTEM s { PROTEIN "p.pdb" }
PROTOCOL p {
    MINIMIZE()
    EQUILIBRATE NVT(temperature=300 K, duration=100 ps, timestep=2 fs)
    PRODUCE(temperature=300 K, duration=10 ns, timestep=2 fs, save_every=10 ps)
}
SELECT a = "protein"
WINDOW 2 ns TO 8 ns STRIDE 5 ps
COMPUTE r = rmsd(target=a) BLOCK_AVG 2
"""
    diags_stride = lint_source(bad_stride_code)
    pl_003_s = [d for d in diags_stride if d.rule_id == "PL-003"]
    assert len(pl_003_s) == 1
    assert "finer than trajectory save_every" in pl_003_s[0].message


def test_pl_004_trigger_and_clean() -> None:
    """PL-004 (WARNING): WINDOW starts at 0 ns."""
    bad_code = """SYSTEM s { PROTEIN "p.pdb" }
SELECT a = "protein"
WINDOW 0 ns TO 100 ns
COMPUTE r = rmsd(target=a) BLOCK_AVG 5
"""
    diags = lint_source(bad_code)
    pl_004 = [d for d in diags if d.rule_id == "PL-004"]
    assert len(pl_004) == 1
    assert pl_004[0].severity == "WARNING"


def test_pl_005_trigger_and_clean() -> None:
    """PL-005 (WARNING): Cutoff below 0.9 nm."""
    bad_code = """SYSTEM s { PROTEIN "p.pdb" }
PROTOCOL p {
    MINIMIZE(cutoff=0.8 nm)
}
"""
    diags = lint_source(bad_code)
    pl_005 = [d for d in diags if d.rule_id == "PL-005"]
    assert len(pl_005) == 1
    assert pl_005[0].severity == "WARNING"
    assert "below 0.9 nm" in pl_005[0].message

    # Clean: cutoff=1.0 nm
    clean_code = """SYSTEM s { PROTEIN "p.pdb" }
PROTOCOL p {
    MINIMIZE(cutoff=1.0 nm)
}
"""
    diags_clean = lint_source(clean_code)
    assert not any(d.rule_id == "PL-005" for d in diags_clean)


def test_pl_006_trigger_and_clean() -> None:
    """PL-006 (ERROR): H-bond dist > 0.40 nm or angle < 120 deg."""
    bad_code = """SYSTEM s { PROTEIN "p.pdb" }
SELECT d = "protein"
SELECT a = "resname LIG"
COMPUTE h = hbond_occupancy(donor=d, acceptor=a, dist_cutoff=0.45 nm, angle_cutoff=110 deg)
"""
    diags = lint_source(bad_code)
    pl_006 = [d for d in diags if d.rule_id == "PL-006"]
    assert len(pl_006) == 2
    assert all(d.severity == "ERROR" for d in pl_006)


def test_pl_007_trigger_and_clean() -> None:
    """PL-007 (WARNING): Correlated observable without BLOCK_AVG, or window < 20 ns."""
    no_block_code = """SYSTEM s { PROTEIN "p.pdb" }
SELECT a = "protein"
WINDOW 10 ns TO 40 ns
COMPUTE r = rmsd(target=a)
"""
    diags = lint_source(no_block_code)
    pl_007 = [d for d in diags if d.rule_id == "PL-007"]
    assert any("without BLOCK_AVG" in d.message for d in pl_007)

    short_win_code = """SYSTEM s { PROTEIN "p.pdb" }
SELECT a = "protein"
WINDOW 10 ns TO 25 ns
COMPUTE r = rmsd(target=a) BLOCK_AVG 2
"""
    diags_short = lint_source(short_win_code)
    pl_007_short = [d for d in diags_short if d.rule_id == "PL-007"]
    assert any("shorter than 20 ns" in d.message for d in pl_007_short)


def test_pl_009_mmgbsa_window_stride() -> None:
    """PL-009 (WARNING): mmgbsa sample count implied by WINDOW and STRIDE."""
    code = """SYSTEM s { PROTEIN "p.pdb" }
SELECT rec = "protein"
SELECT lig = "resname LIG"
WINDOW 10 ns TO 12 ns STRIDE 100 ps
COMPUTE b = mmgbsa(receptor=rec, ligand=lig) BLOCK_AVG 2
"""
    diags = lint_source(code)
    assert any(d.rule_id == "PL-009" for d in diags)
    assert not any(d.rule_id == "PL-010" for d in diags)
    assert not any(d.rule_id == "PL-008" for d in diags)


def test_pl_012_trigger_and_clean() -> None:
    """PL-012 (WARNING): Unit token in selection string."""
    bad_code = """SYSTEM s { PROTEIN "p.pdb" }
SELECT pocket = "protein and around 4.5 A resname LIG"
"""
    diags = lint_source(bad_code)
    pl_012 = [d for d in diags if d.rule_id == "PL-012"]
    assert len(pl_012) == 1
    assert pl_012[0].severity == "WARNING"
    assert "unit token" in pl_012[0].message.lower()


def test_pl_013_trigger_and_clean() -> None:
    """PL-013 (ERROR): LIGAND is a PDB file without SMILES."""
    bad_code = """SYSTEM s {
    PROTEIN "p.pdb"
    LIGAND "ligand.pdb"
}
"""
    diags = lint_source(bad_code)
    pl_013 = [d for d in diags if d.rule_id == "PL-013"]
    assert len(pl_013) == 1
    assert pl_013[0].severity == "ERROR"

    # Clean with SMILES
    clean_code = """SYSTEM s {
    PROTEIN "p.pdb"
    LIGAND "ligand.pdb"
}
PREPARE {
    parametrize_ligand(charges="nagl", smiles="c1ccccc1")
}
"""
    diags_clean = lint_source(clean_code)
    assert not any(d.rule_id == "PL-013" for d in diags_clean)


def test_require_files_missing_file_raises(tmp_path: Path) -> None:
    """--require-files raises MissingInputFileError for non-existent files."""
    code = """SYSTEM s {
    PROTEIN "missing_target.pdb"
    LIGAND "missing_ligand.sdf"
}
"""
    file_path = tmp_path / "test.mdsl"
    file_path.write_text(code, encoding="utf-8")

    with pytest.raises(MissingInputFileError) as exc_info:
        lint_source(code, filename=str(file_path), require_files=True)
    assert "missing input file" in str(exc_info.value)
