"""Tests for the MDSL parser (LALR and Earley test oracle)."""

import pytest
from hypothesis import given
from hypothesis import strategies as st

from mdsl.parser import (
    MDSLSyntaxError,
    count_ambiguities,
    load_grammar_text,
    parse,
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


def test_grammar_loads() -> None:
    """Grammar text should load with UTF-8 encoding and not be empty."""
    grammar = load_grammar_text()
    assert len(grammar) > 0
    assert "start: statement+" in grammar


def test_reference_protocol_lalr_and_earley() -> None:
    """Reference protocol must parse cleanly under both LALR and Earley."""
    lalr_tree = parse(REFERENCE_PROTOCOL, parser_type="lalr")
    assert lalr_tree.data == "start"

    earley_tree = parse(REFERENCE_PROTOCOL, parser_type="earley")
    assert earley_tree.data == "start"

    # Must have 0 ambiguity nodes
    assert count_ambiguities(earley_tree) == 0


def test_syntax_error_formatting() -> None:
    """Syntax error reports filename:line:col and readable message."""
    bad_code = "TARGET\nSELECT x = 'invalid'"
    with pytest.raises(MDSLSyntaxError) as exc_info:
        parse(bad_code, filename="test_bad.mdsl")

    err_str = str(exc_info.value)
    assert "test_bad.mdsl:" in err_str
    assert "syntax error" in err_str


def test_block_avg_float_rejected() -> None:
    """BLOCK_AVG 2.5 is rejected because BLOCK_AVG requires an INT."""
    bad_code = """SYSTEM s { PROTEIN "p.pdb" }
TARGET local
COMPUTE r = rmsd(target=bb) BLOCK_AVG 2.5
"""
    with pytest.raises(MDSLSyntaxError) as exc_info:
        parse(bad_code)
    assert "syntax error" in str(exc_info.value).lower()


def test_empty_prepare_rejected() -> None:
    """Empty PREPARE { } is rejected by the grammar (requires func_call+)."""
    bad_code = """SYSTEM s { PROTEIN "p.pdb" }
PREPARE { }
"""
    with pytest.raises(MDSLSyntaxError):
        parse(bad_code)


def test_bare_target_rejected() -> None:
    """Bare TARGET without IDENT is rejected."""
    bad_code = "TARGET\n"
    with pytest.raises(MDSLSyntaxError):
        parse(bad_code)


def test_signed_quantities_parsed() -> None:
    """Negative and signed quantities parse without ambiguity."""
    code = """SYSTEM s { PROTEIN "p.pdb" }
PROTOCOL p {
    MINIMIZE(cutoff=-1.5 nm)
}
"""
    tree_lalr = parse(code, parser_type="lalr")
    assert tree_lalr.data == "start"

    tree_earley = parse(code, parser_type="earley")
    assert count_ambiguities(tree_earley) == 0


def test_unit_token_a_vs_identifier_a() -> None:
    """The unit token A (angstrom) and identifier A must parse without ambiguity."""
    code = """SYSTEM A { PROTEIN "A.pdb" }
TARGET local
SELECT A = "name CA"
PROTOCOL A {
    MINIMIZE(cutoff=1.0 A)
}
COMPUTE A = rmsd(target=A)
"""
    tree_lalr = parse(code, parser_type="lalr")
    assert tree_lalr.data == "start"

    tree_earley = parse(code, parser_type="earley")
    assert count_ambiguities(tree_earley) == 0


# --- Hypothesis Property-Based Testing ---

ident_strategy = st.from_regex(r"[a-zA-Z_][a-zA-Z0-9_]{0,10}", fullmatch=True)
unit_strategy = st.sampled_from([
    "nm", "A", "angstrom", "fs", "ps", "ns", "us",
    "kJ/mol", "kcal/mol", "K", "degC", "deg", "rad", "bar", "mol/L"
])


@given(name=ident_strategy, dist=st.floats(min_value=-1000.0, max_value=1000.0, allow_nan=False, allow_infinity=False))
def test_hypothesis_identifier_and_signed_quantity(name: str, dist: float) -> None:
    """Hypothesis test for arbitrary identifier names and signed numbers with units."""
    # Format float cleanly without nan/inf
    val_str = f"{dist:.4f}"
    code = f"""SYSTEM {name} {{
    PROTEIN "input.pdb"
    FORCEFIELD amber14
}}
SELECT {name} = "protein"
WINDOW {val_str} ns TO {val_str} ns
"""
    tree = parse(code, parser_type="lalr")
    assert tree.data == "start"


@given(unit=unit_strategy)
def test_hypothesis_all_units_parsed(unit: str) -> None:
    """Every supported unit token parses properly in quantity."""
    code = f"""SYSTEM s {{ PROTEIN "p.pdb" }}
WINDOW 1.0 {unit} TO 2.0 {unit}
"""
    tree = parse(code, parser_type="lalr")
    assert tree.data == "start"
