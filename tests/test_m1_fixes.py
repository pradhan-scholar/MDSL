"""Tests covering all Section 6.6 and 6.7 M1 review fixes."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from typer.testing import CliRunner

from mdsl.cli import app
from mdsl.linter import ALL_RULES, MissingInputFileError, lint_source
from mdsl.parser import MDSLEncodingError, MDSLSyntaxError, parse, parse_file, read_source_file
from mdsl.provenance import build_provenance_record, write_provenance_file
from mdsl.semantics import (
    InvalidValueError,
    MDSLSemanticError,
    MissingRequiredArgumentError,
    MultipleSystemsError,
    WrongSymbolKindError,
    analyze_source,
)

runner = CliRunner()


# --- Section 6.6 ---


def test_6_6_1_multiple_systems_rejected() -> None:
    """6.6.1: More than one SYSTEM block is a semantic error."""
    code = """SYSTEM sys1 { PROTEIN "a.pdb" }
SYSTEM sys2 { PROTEIN "b.pdb" }
"""
    with pytest.raises(MultipleSystemsError, match="multiple systems are not supported in M1"):
        analyze_source(code)


def test_6_6_2_compare_parses_but_rejected_in_semantics() -> None:
    """6.6.2: COMPARE parses in grammar, rejected in semantic pass."""
    code = """SYSTEM s { PROTEIN "p.pdb" }
SELECT a = "protein"
SELECT b = "resname LIG"
COMPARE a VS b ON [rmsd]
"""
    tree = parse(code)
    assert tree is not None
    with pytest.raises(MDSLSemanticError, match="COMPARE is not supported in M1"):
        analyze_source(code)


def test_6_6_3_symbol_used_before_definition() -> None:
    """6.6.3: Symbol must be defined earlier in the file than where it is used."""
    code = """SYSTEM s { PROTEIN "p.pdb" }
COMPUTE r = rmsd(target=backbone)
SELECT backbone = "protein and name CA"
"""
    with pytest.raises(WrongSymbolKindError, match="used before its definition"):
        analyze_source(code)


@pytest.mark.parametrize(
    "compute_call",
    [
        "rmsd(target=c)",
        "rmsd(target=sel, align_on=c)",
        "hbond_occupancy(donor=c, acceptor=sel)",
        "hbond_occupancy(donor=sel, acceptor=c)",
        "contact_persistence(group1=c, group2=sel)",
        "contact_persistence(group1=sel, group2=c)",
        "mmgbsa(receptor=c, ligand=sel)",
        "mmgbsa(receptor=sel, ligand=c)",
    ],
)
def test_6_6_3_compute_args_require_select_kind(compute_call: str) -> None:
    """6.6.3: target, donor, acceptor, group1, group2, receptor, ligand, align_on must be SELECT."""
    code = f"""SYSTEM s {{ PROTEIN "p.pdb" }}
SELECT sel = "protein"
COMPUTE c = rg(target=sel)
COMPUTE bad = {compute_call}
"""
    with pytest.raises(WrongSymbolKindError, match="must be a SELECT name"):
        analyze_source(code)


def test_6_6_3_visualize_highlight_and_show_hbonds_kinds() -> None:
    """6.6.3: HIGHLIGHT requires SELECT; SHOW_HBONDS requires hbond_occupancy COMPUTE."""
    # HIGHLIGHT with a COMPUTE symbol -> WrongSymbolKindError
    bad_highlight = """SYSTEM s { PROTEIN "p.pdb" }
SELECT sel = "protein"
COMPUTE c = rg(target=sel)
VISUALIZE PYMOL TO "out.pml" {
    HIGHLIGHT c STYLE sticks
}
"""
    with pytest.raises(WrongSymbolKindError, match="HIGHLIGHT argument must be a SELECT name"):
        analyze_source(bad_highlight)

    # SHOW_HBONDS with a SELECT symbol -> WrongSymbolKindError
    bad_hbonds_select = """SYSTEM s { PROTEIN "p.pdb" }
SELECT sel = "protein"
VISUALIZE PYMOL TO "out.pml" {
    SHOW_HBONDS sel MIN_OCCUPANCY 0.3
}
"""
    with pytest.raises(WrongSymbolKindError, match="SHOW_HBONDS argument must be a COMPUTE name"):
        analyze_source(bad_hbonds_select)

    # SHOW_HBONDS with a non-hbond_occupancy COMPUTE -> WrongSymbolKindError
    bad_hbonds_wrong_compute = """SYSTEM s { PROTEIN "p.pdb" }
SELECT sel = "protein"
COMPUTE r = rmsd(target=sel)
VISUALIZE PYMOL TO "out.pml" {
    SHOW_HBONDS r MIN_OCCUPANCY 0.3
}
"""
    with pytest.raises(WrongSymbolKindError, match="must be a COMPUTE made with hbond_occupancy"):
        analyze_source(bad_hbonds_wrong_compute)


def test_6_6_4_pl_008_and_pl_010_deferred() -> None:
    """6.6.4: PL-008 and PL-010 are deferred in --list-rules with reasons and do not fire."""
    rules_by_id = {r.rule_id: r for r in ALL_RULES}
    assert rules_by_id["PL-008"].status == "deferred"
    assert rules_by_id["PL-008"].deferred_reason is not None
    assert "topology" in rules_by_id["PL-008"].deferred_reason.lower()

    assert rules_by_id["PL-010"].status == "deferred"
    assert rules_by_id["PL-010"].deferred_reason is not None
    assert "emitter" in rules_by_id["PL-010"].deferred_reason.lower()

    result = runner.invoke(app, ["lint", "--list-rules"])
    assert result.exit_code == 0
    assert "PL-008" in result.stdout
    assert "PL-010" in result.stdout
    assert "deferred" in result.stdout.lower()


def test_6_6_5_pl_009_uses_only_window_and_stride() -> None:
    """6.6.5: PL-009 checks only the frame count that WINDOW and STRIDE imply."""
    # Without STRIDE, even if save_every is present, PL-009 does not fire
    code_no_stride = """SYSTEM s { PROTEIN "p.pdb" }
PROTOCOL p {
    MINIMIZE()
    EQUILIBRATE NVT(temperature=300 K, duration=100 ps, timestep=2 fs)
    PRODUCE(temperature=300 K, duration=50 ns, timestep=2 fs, save_every=10 ns)
}
SELECT rec = "protein"
SELECT lig = "resname LIG"
WINDOW 10 ns TO 30 ns
COMPUTE b = mmgbsa(receptor=rec, ligand=lig) BLOCK_AVG 2
"""
    diags = lint_source(code_no_stride)
    assert not any(d.rule_id == "PL-009" for d in diags)

    # With STRIDE implying < 100 frames (e.g. 2 ns / 100 ps = 20 frames), PL-009 fires
    code_with_stride = """SYSTEM s { PROTEIN "p.pdb" }
SELECT rec = "protein"
SELECT lig = "resname LIG"
WINDOW 10 ns TO 12 ns STRIDE 100 ps
COMPUTE b = mmgbsa(receptor=rec, ligand=lig) BLOCK_AVG 2
"""
    diags2 = lint_source(code_with_stride)
    assert any(d.rule_id == "PL-009" for d in diags2)


# --- Section 6.7 ---


def test_6_7_1_utf8_bom_and_crlf(tmp_path: Path) -> None:
    """6.7.1: Input files with UTF-8 BOM and CRLF line endings parse cleanly."""
    content = 'SYSTEM s {\r\n    PROTEIN "p.pdb"\r\n}\r\n'
    f = tmp_path / "bom_crlf.mdsl"
    f.write_bytes(b"\xef\xbb\xbf" + content.encode("utf-8"))

    text = read_source_file(f)
    assert "\r" not in text
    tree = parse_file(f)
    assert tree is not None

    res = runner.invoke(app, ["check", str(f)])
    assert res.exit_code == 0


def test_6_7_1_utf16_gives_clear_one_line_error(tmp_path: Path) -> None:
    """6.7.1: UTF-16 file gives a clear one-line error telling user to save as UTF-8."""
    f = tmp_path / "utf16.mdsl"
    f.write_bytes('SYSTEM s { PROTEIN "p.pdb" }\n'.encode("utf-16"))

    with pytest.raises(MDSLEncodingError, match="UTF-8"):
        read_source_file(f)

    res = runner.invoke(app, ["check", str(f)])
    assert res.exit_code != 0
    out = res.stderr + res.stdout
    assert "UTF-8" in out
    assert "Traceback" not in out


@pytest.mark.parametrize(
    "bad_snippet",
    [
        'SYSTEM s { PROTEIN "p.pdb" }\nPROTOCOL p { EQUILIBRATE NVT(temperature=300 K, duration=0 ps, timestep=2 fs) }',
        'SYSTEM s { PROTEIN "p.pdb" }\nPROTOCOL p { EQUILIBRATE NVT(temperature=300 K, duration=10 ps, timestep=0 fs) }',
        'SYSTEM s { PROTEIN "p.pdb" }\nPROTOCOL p { PRODUCE(temperature=300 K, duration=10 ns, timestep=2 fs, save_every=0 ps) }',
        'SYSTEM s { PROTEIN "p.pdb" }\nPROTOCOL p { PRODUCE(temperature=300 K, duration=10 ns, timestep=2 fs, save_every=10 ps, checkpoint_every=-1 ns) }',
        'SYSTEM s { PROTEIN "p.pdb" }\nPROTOCOL p { MINIMIZE(cutoff=0 nm) }',
        'SYSTEM s { PROTEIN "p.pdb" }\nPREPARE { solvate(padding=-0.5 nm) }',
        'SYSTEM s { PROTEIN "p.pdb" }\nSELECT a = "protein"\nSELECT b = "resname LIG"\nCOMPUTE h = hbond_occupancy(donor=a, acceptor=b, dist_cutoff=0 nm)',
        'SYSTEM s { PROTEIN "p.pdb" }\nPROTOCOL p { EQUILIBRATE NPT(temperature=300 K, pressure=0 bar, duration=10 ps, timestep=2 fs) }',
        'SYSTEM s { PROTEIN "p.pdb" }\nPROTOCOL p { EQUILIBRATE NVT(temperature=0 K, duration=10 ps, timestep=2 fs) }',
        'SYSTEM s { PROTEIN "p.pdb" }\nPROTOCOL p { EQUILIBRATE NVT(temperature=-273.15 degC, duration=10 ps, timestep=2 fs) }',
        'SYSTEM s { PROTEIN "p.pdb" }\nPREPARE { add_ions(concentration=-0.1 mol/L) }',
        'SYSTEM s { PROTEIN "p.pdb" }\nSELECT a = "protein"\nSELECT b = "resname LIG"\nCOMPUTE h = hbond_occupancy(donor=a, acceptor=b, angle_cutoff=0 deg)',
        'SYSTEM s { PROTEIN "p.pdb" }\nSELECT a = "protein"\nSELECT b = "resname LIG"\nCOMPUTE h = hbond_occupancy(donor=a, acceptor=b, angle_cutoff=185 deg)',
    ],
)
def test_6_7_2_physical_sanity_limits(bad_snippet: str) -> None:
    """6.7.2: Physical sanity violations raise InvalidValueError with line:col."""
    with pytest.raises(InvalidValueError) as exc_info:
        analyze_source(bad_snippet)
    assert exc_info.value.line >= 2


def test_6_7_2_boundary_allowed_values() -> None:
    """6.7.2: concentration=0 mol/L and angle_cutoff=180 deg are valid."""
    code = """SYSTEM s { PROTEIN "p.pdb" }
PREPARE {
    add_ions(concentration=0 mol/L)
}
SELECT a = "protein"
SELECT b = "resname LIG"
COMPUTE h = hbond_occupancy(donor=a, acceptor=b, angle_cutoff=180 deg)
"""
    prog = analyze_source(code)
    assert prog is not None


def test_6_7_3_locations_not_line_1_col_1(tmp_path: Path) -> None:
    """6.7.3: Missing-argument error, PL-013, and --require-files point to exact line, not 1:1."""
    # 1. Missing-argument error points to stage line (line 3)
    code_missing = """SYSTEM s {
    PROTEIN "p.pdb"
}
PROTOCOL p {
    EQUILIBRATE NVT(temperature=300 K)
}
"""
    with pytest.raises(MissingRequiredArgumentError) as exc_info:
        analyze_source(code_missing)
    assert exc_info.value.line == 5

    # 2. PL-013 points to the LIGAND line (line 3), not SYSTEM line (line 1)
    code_pl013 = """SYSTEM s {
    PROTEIN "p.pdb"
    LIGAND "lig.pdb"
}
"""
    diags = lint_source(code_pl013)
    pl013 = [d for d in diags if d.rule_id == "PL-013"]
    assert len(pl013) == 1
    assert pl013[0].line == 3

    # 3. --require-files points to the line naming the missing file (line 3)
    p_file = tmp_path / "p.pdb"
    p_file.write_text("ATOM\n", encoding="utf-8")
    mdsl_file = tmp_path / "req.mdsl"
    code_req = f"""SYSTEM s {{
    PROTEIN "{p_file.name}"
    LIGAND "missing_lig.sdf"
}}
"""
    mdsl_file.write_text(code_req, encoding="utf-8")
    with pytest.raises(MissingInputFileError) as req_exc:
        lint_source(code_req, filename=str(mdsl_file), require_files=True)
    assert req_exc.value.line == 3


def test_6_7_4_missing_argument_lists_all_missing() -> None:
    """6.7.4: Missing-argument error lists all missing required arguments in one message."""
    code = """SYSTEM s { PROTEIN "p.pdb" }
PROTOCOL p {
    EQUILIBRATE NPT(temperature=300 K)
}
"""
    with pytest.raises(MissingRequiredArgumentError) as exc_info:
        analyze_source(code)
    msg = str(exc_info.value)
    assert "pressure" in msg
    assert "duration" in msg
    assert "timestep" in msg


def test_6_7_5_pl_003_unevaluated_is_warning_no_info() -> None:
    """6.7.5: When PL-003 cannot be evaluated, severity is WARNING and there is no INFO."""
    code = """SYSTEM s {
    TOPOLOGY "top.pdb"
    TRAJECTORY "traj.xtc"
}
WINDOW 0 ns TO 10 ns
"""
    diags = lint_source(code)
    pl003 = [d for d in diags if d.rule_id == "PL-003"]
    assert len(pl003) == 1
    assert pl003[0].severity == "WARNING"
    assert all(d.severity in ("ERROR", "WARNING") for d in diags)


def test_6_7_6_eof_syntax_error_message() -> None:
    """6.7.6: Syntax error at EOF says 'unexpected end of file'."""
    code = 'SYSTEM s {\n    PROTEIN "p.pdb"\n'
    with pytest.raises(MDSLSyntaxError, match="unexpected end of file"):
        parse(code)


def test_6_7_7_provenance_sidecar_requirements(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """6.7.7: Relative source.path, lib versions, resolved PREPARE/COMPUTE/WINDOW/EXPORT, uniform 'source', K temp."""
    monkeypatch.chdir(tmp_path)
    mdsl_path = tmp_path / "sub" / "proto.mdsl"
    mdsl_path.parent.mkdir()
    mdsl_path.write_text(
        """SYSTEM s {
    PROTEIN "p.pdb"
    FORCEFIELD amber14
}
PREPARE {
    protonate(ph=7.4)
}
PROTOCOL p {
    MINIMIZE()
    EQUILIBRATE NVT(temperature=26.85 degC, duration=100 ps, timestep=2 fs)
}
SELECT a = "protein"
WINDOW 10 ns TO 50 ns STRIDE 100 ps
COMPUTE r = rmsd(target=a) BLOCK_AVG 5
EXPORT "out/audit" FORMAT [CSV, PROVENANCE]
""",
        encoding="utf-8",
    )

    out = write_provenance_file(mdsl_path, cwd=tmp_path)
    data = json.loads(out.read_text(encoding="utf-8"))

    # source.path is relative, never absolute
    assert not Path(data["source"]["path"]).is_absolute()
    assert data["source"]["path"] == str(Path("sub") / "proto.mdsl")

    # library versions recorded
    lib_vers = data["environment"]["library_versions"]
    for pkg in ("lark", "pint", "typer", "rich"):
        assert pkg in lib_vers
        assert lib_vers[pkg] != "unknown"

    # no "is_default" anywhere; "source" used everywhere
    dumped = json.dumps(data)
    assert "is_default" not in dumped

    # stages have temperature in kelvin and explicit/default sources
    nvt_stage = data["protocol"]["stages"][1]
    assert nvt_stage["parameters"]["temperature"]["value"] == "300.0 K"
    assert nvt_stage["parameters"]["temperature"]["source"] == "explicit"
    assert nvt_stage["parameters"]["cutoff"]["source"] == "default"

    # prepare, computes, window, exports recorded with "source"
    assert data["prepare"][0]["call"] == "protonate"
    assert data["prepare"][0]["arguments"]["ph"]["source"] == "explicit"
    assert data["computes"][0]["name"] == "r"
    assert data["computes"][0]["arguments"]["ref"]["source"] == "default"
    assert data["window"]["start"]["source"] == "explicit"
    assert data["exports"][0]["formats"]["source"] == "explicit"

    # build_provenance_record works with default cwd too
    prog = analyze_source(read_source_file(mdsl_path), filename=mdsl_path)
    rec = build_provenance_record(mdsl_path, prog)
    assert not Path(rec["source"]["path"]).is_absolute()
