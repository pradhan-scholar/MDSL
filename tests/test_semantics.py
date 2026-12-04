"""Tests for MDSL semantics, unit system, symbol resolution, and schema enforcement."""

import math

import pytest

from mdsl.semantics import (
    ConflictingStageParameterError,
    DimensionError,
    DuplicateArgumentError,
    DuplicateSymbolError,
    InvalidValueError,
    MissingRequiredArgumentError,
    MissingUnitError,
    SourceLocation,
    UndefinedSymbolError,
    UnknownArgumentError,
    UnknownFunctionError,
    UnknownStageError,
    analyze_source,
    parse_quantity,
    ureg,
)

REFERENCE_PROTOCOL = """SYSTEM pdac_cinnamic_complex {
    PROTEIN "inputs/target.pdb"
    LIGAND "inputs/ligand.sdf"
    FORCEFIELD amber14
}

TARGET kaggle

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

COMPUTE bb_rmsd  = rmsd(target=backbone, ref="frame_0") BLOCK_AVG 5
COMPUTE hbonds   = hbond_occupancy(donor=pocket, acceptor=ligand, dist_cutoff=0.35 nm, angle_cutoff=135 deg)
COMPUTE binding  = mmgbsa(receptor=receptor, ligand=ligand, solvent_model="obc2") BLOCK_AVG 5

VISUALIZE PYMOL TO "results/pocket_summary.pml" {
    HIGHLIGHT pocket STYLE sticks
    SHOW_HBONDS hbonds MIN_OCCUPANCY 0.30
    LABELS OFF
}

EXPORT "results/audit" FORMAT [CSV, PROVENANCE]
"""


# --- Schema Section 2.2 Mandatory Unit Tests ---


def test_mandatory_conversion_1_kcal_to_kj() -> None:
    """1 kcal/mol == 4.184 kJ/mol within floating-point tolerance."""
    q_kcal = parse_quantity("1.0", "kcal/mol", SourceLocation())
    q_kj = q_kcal.to("kJ/mol").magnitude
    assert math.isclose(q_kj, 4.184, rel_tol=1e-5)


def test_mandatory_conversion_0_degc_to_kelvin() -> None:
    """0 degC == 273.15 K exact conversion on temperature scale."""
    q_degc = parse_quantity("0.0", "degC", SourceLocation())
    q_k = q_degc.to("kelvin").magnitude
    assert math.isclose(q_k, 273.15, rel_tol=1e-9)


def test_mandatory_conversion_1_angstrom_to_nm() -> None:
    """1 A == 0.1 nm compared with math.isclose tolerance 1e-9."""
    q_a = parse_quantity("1.0", "A", SourceLocation())
    q_nm = q_a.to("nm").magnitude
    assert math.isclose(q_nm, 0.1, rel_tol=1e-9)


def test_unit_token_a_is_angstrom_never_ampere() -> None:
    """Unit token 'A' must have length dimensionality [length] and NEVER electric current."""
    q = parse_quantity("1.0", "A", SourceLocation())
    length_dim = ureg.get_dimensionality("[length]")
    assert q.pint_quantity.dimensionality == length_dim
    # Also verify explicitly it converts to 1e-10 m
    assert math.isclose(q.to("meter").magnitude, 1e-10, rel_tol=1e-9)


def test_distance_equivalence_nm_and_angstrom() -> None:
    """0.35 nm and 3.5 A are treated as the same physical distance."""
    q1 = parse_quantity("0.35", "nm", SourceLocation())
    q2 = parse_quantity("3.5", "A", SourceLocation())
    assert q1.is_close(q2, rel_tol=1e-9)


# --- Dimension & Unit Diagnostics ---


def test_missing_unit_error_reports_line_col() -> None:
    """dist_cutoff=0.35 without a unit raises MissingUnitError with line:col."""
    code = """SYSTEM s { PROTEIN "p.pdb" }
SELECT a = "protein"
SELECT b = "resname LIG"
COMPUTE h = hbond_occupancy(donor=a, acceptor=b, dist_cutoff=0.35)
"""
    with pytest.raises(MissingUnitError) as exc_info:
        analyze_source(code, filename="test_units.mdsl")

    err_msg = str(exc_info.value)
    assert "test_units.mdsl:4:" in err_msg
    assert "explicit physical unit" in err_msg


def test_dimension_error_names_both_dimensions() -> None:
    """dist_cutoff=50 ps raises DimensionError naming both [time] and [length]."""
    code = """SYSTEM s { PROTEIN "p.pdb" }
SELECT a = "protein"
SELECT b = "resname LIG"
COMPUTE h = hbond_occupancy(donor=a, acceptor=b, dist_cutoff=50 ps)
"""
    with pytest.raises(DimensionError) as exc_info:
        analyze_source(code, filename="test_dim.mdsl")

    err_msg = str(exc_info.value)
    assert "[time]" in err_msg
    assert "[length]" in err_msg


# --- Schema & Required Arguments ---


def test_reference_protocol_analyzes_cleanly() -> None:
    """Reference protocol must pass semantic analysis cleanly."""
    prog = analyze_source(REFERENCE_PROTOCOL, filename="reference.mdsl")
    assert prog.system is not None
    assert prog.system.name == "pdac_cinnamic_complex"
    assert prog.protocol is not None
    assert len(prog.protocol.stages) == 4
    assert prog.effective_params is not None
    assert math.isclose(prog.effective_params.cutoff.to("nm").magnitude, 1.0)
    assert prog.effective_params.constraints == "hbonds"
    assert prog.effective_params.hmr is False


def test_produce_missing_required_arguments() -> None:
    """PRODUCE() with no arguments is rejected naming missing arguments."""
    code = """SYSTEM s { PROTEIN "p.pdb" }
PROTOCOL p {
    PRODUCE()
}
"""
    with pytest.raises(MissingRequiredArgumentError) as exc_info:
        analyze_source(code)
    assert "Missing required argument" in str(exc_info.value)


def test_equilibrate_unknown_stage() -> None:
    """EQUILIBRATE NVE is rejected with UnknownStageError."""
    code = """SYSTEM s { PROTEIN "p.pdb" }
PROTOCOL p {
    EQUILIBRATE NVE(temperature=300 K, duration=100 ps, timestep=2 fs)
}
"""
    with pytest.raises(UnknownStageError) as exc_info:
        analyze_source(code)
    assert "Unknown equilibration stage 'NVE'" in str(exc_info.value)


def test_unknown_function_did_you_mean() -> None:
    """Unknown compute function raises UnknownFunctionError with suggestion."""
    code = """SYSTEM s { PROTEIN "p.pdb" }
SELECT a = "protein"
COMPUTE r = rms_d(target=a)
"""
    with pytest.raises(UnknownFunctionError) as exc_info:
        analyze_source(code)
    assert "Did you mean 'rmsd'?" in str(exc_info.value)


def test_unknown_argument_did_you_mean() -> None:
    """Unknown argument raises UnknownArgumentError with suggestion."""
    code = """SYSTEM s { PROTEIN "p.pdb" }
PROTOCOL p {
    MINIMIZE(max_iter=5000)
}
"""
    with pytest.raises(UnknownArgumentError) as exc_info:
        analyze_source(code)
    assert "Unknown argument 'max_iter'" in str(exc_info.value)
    assert "Did you mean 'max_iterations'?" in str(exc_info.value)


def test_duplicate_argument_rejected() -> None:
    """Supplying the same argument twice in a call raises DuplicateArgumentError."""
    code = """SYSTEM s { PROTEIN "p.pdb" }
PROTOCOL p {
    MINIMIZE(max_iterations=5000, max_iterations=1000)
}
"""
    with pytest.raises(DuplicateArgumentError) as exc_info:
        analyze_source(code)
    assert "Duplicate argument 'max_iterations'" in str(exc_info.value)


def test_minimize_max_iterations_non_integer_rejected() -> None:
    """max_iterations=5000.5 or -1 is rejected."""
    code_float = """SYSTEM s { PROTEIN "p.pdb" }
PROTOCOL p {
    MINIMIZE(max_iterations=5000.5)
}
"""
    with pytest.raises(InvalidValueError):
        analyze_source(code_float)

    code_neg = """SYSTEM s { PROTEIN "p.pdb" }
PROTOCOL p {
    MINIMIZE(max_iterations=-100)
}
"""
    with pytest.raises(InvalidValueError):
        analyze_source(code_neg)


# --- Symbols & Namespaces ---


def test_duplicate_symbol_error() -> None:
    """Defining both SELECT x and COMPUTE x raises DuplicateSymbolError."""
    code = """SYSTEM s { PROTEIN "p.pdb" }
SELECT my_var = "protein"
COMPUTE my_var = rmsd(target=my_var)
"""
    with pytest.raises(DuplicateSymbolError) as exc_info:
        analyze_source(code)
    assert "Symbol 'my_var' already defined" in str(exc_info.value)


def test_undefined_symbol_error() -> None:
    """Referencing an undefined symbol raises UndefinedSymbolError."""
    code = """SYSTEM s { PROTEIN "p.pdb" }
COMPUTE r = rmsd(target=missing_selection)
"""
    with pytest.raises(UndefinedSymbolError) as exc_info:
        analyze_source(code)
    assert "Undefined symbol 'missing_selection'" in str(exc_info.value)


# --- System-Wide Parameter Propagation & Consistency ---


def test_conflicting_stage_parameters_rejected() -> None:
    """Specifying different cutoffs in different stages raises ConflictingStageParameterError."""
    code = """SYSTEM s { PROTEIN "p.pdb" }
PROTOCOL p {
    MINIMIZE(cutoff=1.0 nm)
    EQUILIBRATE NVT(temperature=300 K, duration=100 ps, timestep=2 fs, cutoff=1.2 nm)
}
"""
    with pytest.raises(ConflictingStageParameterError) as exc_info:
        analyze_source(code)
    assert "Conflicting 'cutoff' values across stages" in str(exc_info.value)


def test_forcefield_restricted_to_amber14_in_m1() -> None:
    """Only amber14 is allowed for FORCEFIELD in M1."""
    code = """SYSTEM s {
    PROTEIN "p.pdb"
    FORCEFIELD charmm36
}
"""
    with pytest.raises(InvalidValueError) as exc_info:
        analyze_source(code)
    assert "Only 'amber14' is supported in M1" in str(exc_info.value)
