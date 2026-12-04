"""Additional unit tests to exercise remaining uncovered edge cases and branches."""

from pathlib import Path

import pytest
from typer.testing import CliRunner

from mdsl.cli import app
from mdsl.parser import (
    create_parser,
    get_parser,
    parse_file,
)
from mdsl.provenance import (
    _serialize_value,
    write_provenance_file,
)
from mdsl.semantics import (
    DimensionError,
    InvalidValueError,
    MDSLSemanticError,
    MissingRequiredArgumentError,
    UndefinedSymbolError,
    UnknownFunctionError,
    analyze_source,
)

runner = CliRunner()


def test_parser_edge_cases(tmp_path: Path) -> None:
    # Test invalid parser types
    with pytest.raises(ValueError, match="Unsupported parser_type"):
        create_parser("invalid")  # type: ignore

    with pytest.raises(ValueError, match="Unsupported parser_type"):
        get_parser("invalid")  # type: ignore

    # Test parse_file
    sample_file = tmp_path / "sample.mdsl"
    sample_file.write_text("TARGET local\n", encoding="utf-8")
    tree = parse_file(sample_file)
    assert tree.data == "start"


def test_provenance_edge_cases(tmp_path: Path) -> None:
    # Non-existent file
    with pytest.raises(FileNotFoundError):
        write_provenance_file(tmp_path / "nonexistent.mdsl")

    # Serialize fallback
    class CustomObj:
        def __str__(self) -> str:
            return "custom_repr"

    assert _serialize_value(CustomObj()) == "custom_repr"
    assert _serialize_value(None) is None


def test_semantics_edge_cases() -> None:
    # Quantity non-dimensional mismatch
    code_qty_where_string = """SYSTEM s { PROTEIN "p.pdb" }
PREPARE {
    parametrize_ligand(charges=10 ps)
}
"""
    with pytest.raises(DimensionError, match="does not accept a physical quantity"):
        analyze_source(code_qty_where_string)

    # Boolean invalid string
    code_bad_bool = """SYSTEM s { PROTEIN "p.pdb" }
PROTOCOL p {
    MINIMIZE(hmr=maybe)
}
"""
    with pytest.raises(InvalidValueError, match="must be 'true' or 'false'"):
        analyze_source(code_bad_bool)

    # Missing required in compute
    code_prepare_req = """SYSTEM s { PROTEIN "p.pdb" }
SELECT d = "protein"
COMPUTE h = hbond_occupancy(donor=d)
"""
    with pytest.raises(MissingRequiredArgumentError, match="Missing required argument\\(s\\) in call to 'hbond_occupancy': acceptor"):
        analyze_source(code_prepare_req)

    # Compare statement is deferred in M1
    code_compare_undef = """SYSTEM s { PROTEIN "p.pdb" }
SELECT a = "protein"
COMPARE a VS missing ON [rmsd]
"""
    with pytest.raises(MDSLSemanticError, match="COMPARE is not supported in M1"):
        analyze_source(code_compare_undef)

    # Visualize undefined symbol in highlight
    code_vis_undef = """SYSTEM s { PROTEIN "p.pdb" }
VISUALIZE PYMOL TO "out.pml" {
    HIGHLIGHT not_there STYLE cartoon
}
"""
    with pytest.raises(UndefinedSymbolError, match="Undefined symbol 'not_there'"):
        analyze_source(code_vis_undef)

    # Visualize unknown style
    code_bad_style = """SYSTEM s { PROTEIN "p.pdb" }
SELECT a = "protein"
VISUALIZE PYMOL TO "out.pml" {
    HIGHLIGHT a STYLE wireframe
}
"""
    with pytest.raises(InvalidValueError, match="Unknown visual style 'wireframe'"):
        analyze_source(code_bad_style)

    # Export unknown format
    code_bad_export = """SYSTEM s { PROTEIN "p.pdb" }
EXPORT "out" FORMAT [PDF]
"""
    with pytest.raises(InvalidValueError, match="Unknown export format 'PDF'"):
        analyze_source(code_bad_export)

    # WINDOW stride non-time dimension
    code_bad_stride = """SYSTEM s { PROTEIN "p.pdb" }
WINDOW 1 ns TO 10 ns STRIDE 5 nm
"""
    with pytest.raises(DimensionError, match="expected \\[time\\]"):
        analyze_source(code_bad_stride)

    # WINDOW start non-time dimension
    code_bad_win_start = """SYSTEM s { PROTEIN "p.pdb" }
WINDOW 1 nm TO 10 ns
"""
    with pytest.raises(DimensionError, match="expected \\[time\\]"):
        analyze_source(code_bad_win_start)

    # Unknown prepare func
    code_unknown_prep = """SYSTEM s { PROTEIN "p.pdb" }
PREPARE {
    equilibrate_solvent()
}
"""
    with pytest.raises(UnknownFunctionError, match="Unknown PREPARE function"):
        analyze_source(code_unknown_prep)


def test_cli_error_paths(tmp_path: Path) -> None:
    # CLI check non-existent file
    res = runner.invoke(app, ["check", str(tmp_path / "nonexistent.mdsl")])
    assert res.exit_code != 0

    # CLI check require-files fails on missing file
    bad_req_file = tmp_path / "req.mdsl"
    bad_req_file.write_text('SYSTEM s { PROTEIN "missing.pdb" }\n', encoding="utf-8")
    res_req = runner.invoke(app, ["check", str(bad_req_file), "--require-files"])
    assert res_req.exit_code != 0

    # CLI lint with missing file argument
    res_lint_nofile = runner.invoke(app, ["lint"])
    assert res_lint_nofile.exit_code != 0

    # CLI lint non-existent file
    res_lint_nonexist = runner.invoke(app, ["lint", str(tmp_path / "nofile.mdsl")])
    assert res_lint_nonexist.exit_code != 0

    # CLI lint with require-files failure
    res_lint_req = runner.invoke(app, ["lint", str(bad_req_file), "--require-files"])
    assert res_lint_req.exit_code != 0
