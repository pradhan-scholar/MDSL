"""Semantic analysis, unit checking, symbol table, and schema enforcement for MDSL."""

from __future__ import annotations

import difflib
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pint
from lark import Token, Tree

# --- Pint Unit Registry Setup ---
# Initialize unit registry and override/ensure domain-specific units
ureg: pint.UnitRegistry = pint.UnitRegistry()
# CRITICAL: MDSL specifies that token 'A' means angstrom (10^-10 m), never Pint's default ampere!
ureg.define("A = 1 * angstrom")
# Define [angle] dimension so deg and rad have explicit [angle] dimensionality instead of dimensionless
ureg.define("[angle]")
ureg.define("rad = 1 * [angle] = radian")
ureg.define("deg = pi / 180 * rad = degree")

# Canonical dimension names for readable diagnostics
DIMENSION_NAMES = {
    ureg.get_dimensionality("[length]"): "[length]",
    ureg.get_dimensionality("[time]"): "[time]",
    ureg.get_dimensionality("[temperature]"): "[temperature]",
    ureg.get_dimensionality("[pressure]"): "[pressure]",
    ureg.get_dimensionality("[energy] / [substance]"): "[energy] / [substance]",
    ureg.get_dimensionality("[angle]"): "[angle]",
    ureg.get_dimensionality("[substance] / [length] ** 3"): "[substance] / [length]³",
}


def get_dimension_name(dim: Any) -> str:
    """Format dimensionality for error messages."""
    return DIMENSION_NAMES.get(dim, str(dim))


# --- Exceptions ---


class MDSLSemanticError(Exception):
    """Base class for all MDSL semantic analysis errors."""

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
        full_msg = f"{self.filename}:{self.line}:{self.column}: semantic error: {message}"
        super().__init__(full_msg)


class MissingUnitError(MDSLSemanticError):
    """Raised when a dimensioned quantity lacks an explicit unit."""


class DimensionError(MDSLSemanticError):
    """Raised when an argument receives an incompatible physical dimension."""


class UnknownStageError(MDSLSemanticError):
    """Raised when an unsupported simulation stage is encountered."""


class UnknownFunctionError(MDSLSemanticError):
    """Raised when an unallowlisted function is called."""


class UnknownArgumentError(MDSLSemanticError):
    """Raised when an unrecognized argument is provided."""


class DuplicateArgumentError(MDSLSemanticError):
    """Raised when an argument is specified more than once in a call."""


class DuplicateSymbolError(MDSLSemanticError):
    """Raised when a symbol name is defined more than once in the unified namespace."""


class UndefinedSymbolError(MDSLSemanticError):
    """Raised when referencing an identifier that was never defined."""


class ConflictingStageParameterError(MDSLSemanticError):
    """Raised when system-wide stage parameters differ across stages."""


class MissingRequiredArgumentError(MDSLSemanticError):
    """Raised when a mandatory argument is missing from a stage or call."""


class InvalidValueError(MDSLSemanticError):
    """Raised when an argument value violates allowed enums or constraints."""


class WrongSymbolKindError(MDSLSemanticError):
    """Raised when a symbol is used with the wrong kind (e.g. COMPUTE name used where SELECT expected)."""


class MultipleSystemsError(MDSLSemanticError):
    """Raised when more than one SYSTEM block is present in a file."""


# --- Data Structures / AST ---


@dataclass
class SourceLocation:
    filename: str = "<source>"
    line: int = 1
    column: int = 1


@dataclass
class QuantityValue:
    magnitude: float
    unit: str
    pint_quantity: Any
    loc: SourceLocation

    def to(self, target_unit: str) -> Any:
        return self.pint_quantity.to(target_unit)

    def is_close(self, other: QuantityValue, rel_tol: float = 1e-9) -> bool:
        if self.pint_quantity.dimensionality != other.pint_quantity.dimensionality:
            return False
        val1 = self.pint_quantity.to_base_units().magnitude
        val2 = other.pint_quantity.to_base_units().magnitude
        return math.isclose(val1, val2, rel_tol=rel_tol)


@dataclass
class SystemBlock:
    name: str
    protein: str | None = None
    ligand: str | None = None
    forcefield: str | None = None
    topology: str | None = None
    trajectory: str | None = None
    prop_locs: dict[str, SourceLocation] = field(default_factory=dict)
    loc: SourceLocation = field(default_factory=SourceLocation)


@dataclass
class TargetStmt:
    target: str  # 'local' or 'kaggle'
    loc: SourceLocation = field(default_factory=SourceLocation)


@dataclass
class FunctionCall:
    name: str
    args: dict[str, Any]
    arg_locs: dict[str, SourceLocation]
    loc: SourceLocation = field(default_factory=SourceLocation)


@dataclass
class Stage:
    stage_type: str  # 'MINIMIZE', 'EQUILIBRATE_NVT', 'EQUILIBRATE_NPT', 'PRODUCE'
    name: str
    args: dict[str, Any]
    arg_locs: dict[str, SourceLocation]
    loc: SourceLocation = field(default_factory=SourceLocation)


@dataclass
class ProtocolBlock:
    name: str
    stages: list[Stage]
    loc: SourceLocation = field(default_factory=SourceLocation)


@dataclass
class SelectStmt:
    name: str
    query: str
    loc: SourceLocation = field(default_factory=SourceLocation)


@dataclass
class WindowStmt:
    start: QuantityValue
    end: QuantityValue
    stride: QuantityValue | None = None
    loc: SourceLocation = field(default_factory=SourceLocation)


@dataclass
class ComputeStmt:
    name: str
    call: FunctionCall
    block_avg: int | None = None
    loc: SourceLocation = field(default_factory=SourceLocation)


@dataclass
class CompareStmt:
    name1: str
    name2: str
    on_list: list[str]
    loc: SourceLocation = field(default_factory=SourceLocation)


@dataclass
class VisualizeProp:
    prop_type: str  # 'highlight', 'hbonds', 'labels'
    target: str | None = None
    style: str | None = None
    min_occupancy: float | None = None
    labels_on: bool | None = None
    loc: SourceLocation = field(default_factory=SourceLocation)


@dataclass
class VisualizeBlock:
    tool: str  # 'PYMOL'
    output_path: str
    props: list[VisualizeProp]
    loc: SourceLocation = field(default_factory=SourceLocation)


@dataclass
class ExportStmt:
    output_path: str
    formats: list[str]
    loc: SourceLocation = field(default_factory=SourceLocation)


@dataclass
class ResolvedParameters:
    cutoff: QuantityValue
    constraints: str
    hmr: bool


@dataclass
class MDSLProgram:
    system: SystemBlock | None = None
    target: TargetStmt | None = None
    prepare_calls: list[FunctionCall] = field(default_factory=list)
    protocol: ProtocolBlock | None = None
    selections: dict[str, SelectStmt] = field(default_factory=dict)
    window: WindowStmt | None = None
    computes: dict[str, ComputeStmt] = field(default_factory=dict)
    compares: list[CompareStmt] = field(default_factory=list)
    visualizes: list[VisualizeBlock] = field(default_factory=list)
    exports: list[ExportStmt] = field(default_factory=list)
    symbols: dict[str, SourceLocation] = field(default_factory=dict)
    effective_params: ResolvedParameters | None = None


# --- Argument Schema Definitions ---

# Type specifications:
# "[dimension]" -> QuantityValue with given dimension
# "INT" -> int >= 0
# "FLOAT" -> float / number
# "STRING" -> str
# "IDENT" -> str (unquoted identifier)
# "IDENT_OR_STRING" -> str
# "BOOL" -> bool (from IDENT true/false)
# "SYMBOL" -> symbol reference (must resolve in symbol table)

STAGE_ARG_SPECS = {
    "MINIMIZE": {
        "max_iterations": {"req": False, "type": "INT", "default": 5000},
        "cutoff": {"req": False, "type": "[length]", "default": "1.0 nm"},
        "constraints": {"req": False, "type": "IDENT_OR_STRING", "default": "hbonds"},
        "hmr": {"req": False, "type": "BOOL", "default": False},
    },
    "EQUILIBRATE_NVT": {
        "temperature": {"req": True, "type": "[temperature]"},
        "duration": {"req": True, "type": "[time]"},
        "timestep": {"req": True, "type": "[time]"},
        "cutoff": {"req": False, "type": "[length]", "default": "1.0 nm"},
        "constraints": {"req": False, "type": "IDENT_OR_STRING", "default": "hbonds"},
        "hmr": {"req": False, "type": "BOOL", "default": False},
    },
    "EQUILIBRATE_NPT": {
        "temperature": {"req": True, "type": "[temperature]"},
        "pressure": {"req": True, "type": "[pressure]"},
        "duration": {"req": True, "type": "[time]"},
        "timestep": {"req": True, "type": "[time]"},
        "cutoff": {"req": False, "type": "[length]", "default": "1.0 nm"},
        "constraints": {"req": False, "type": "IDENT_OR_STRING", "default": "hbonds"},
        "hmr": {"req": False, "type": "BOOL", "default": False},
    },
    "PRODUCE": {
        "temperature": {"req": True, "type": "[temperature]"},
        "duration": {"req": True, "type": "[time]"},
        "timestep": {"req": True, "type": "[time]"},
        "save_every": {"req": True, "type": "[time]"},
        "pressure": {"req": False, "type": "[pressure]", "default": None},
        "checkpoint_every": {"req": False, "type": "[time]", "default": "1 ns"},
        "cutoff": {"req": False, "type": "[length]", "default": "1.0 nm"},
        "constraints": {"req": False, "type": "IDENT_OR_STRING", "default": "hbonds"},
        "hmr": {"req": False, "type": "BOOL", "default": False},
    },
}

PREPARE_FUNC_SPECS = {
    "protonate": {
        "ph": {"req": False, "type": "FLOAT", "default": 7.0},
    },
    "parametrize_ligand": {
        "charges": {"req": False, "type": "IDENT_OR_STRING", "default": "nagl"},
        "smiles": {"req": False, "type": "STRING", "default": None},
        "model": {"req": False, "type": "STRING", "default": None},
    },
    "solvate": {
        "padding": {"req": False, "type": "[length]", "default": "1.0 nm"},
        "water": {"req": False, "type": "IDENT_OR_STRING", "default": "tip3p"},
    },
    "add_ions": {
        "salt": {"req": False, "type": "IDENT_OR_STRING", "default": "NaCl"},
        "concentration": {"req": False, "type": "[substance] / [length] ** 3", "default": "0.15 mol/L"},
    },
}

COMPUTE_FUNC_SPECS = {
    "rmsd": {
        "target": {"req": True, "type": "SYMBOL"},
        "ref": {"req": False, "type": "IDENT_OR_STRING", "default": "frame_0"},
        "align_on": {"req": False, "type": "SYMBOL", "default": None},
    },
    "rmsf": {
        "target": {"req": True, "type": "SYMBOL"},
    },
    "rg": {
        "target": {"req": True, "type": "SYMBOL"},
    },
    "sasa": {
        "target": {"req": True, "type": "SYMBOL"},
    },
    "hbond_occupancy": {
        "donor": {"req": True, "type": "SYMBOL"},
        "acceptor": {"req": True, "type": "SYMBOL"},
        "dist_cutoff": {"req": False, "type": "[length]", "default": "0.35 nm"},
        "angle_cutoff": {"req": False, "type": "[angle]", "default": "135 deg"},
    },
    "contact_persistence": {
        "group1": {"req": True, "type": "SYMBOL"},
        "group2": {"req": True, "type": "SYMBOL"},
        "dist_cutoff": {"req": False, "type": "[length]", "default": "0.45 nm"},
    },
    "mmgbsa": {
        "receptor": {"req": True, "type": "SYMBOL"},
        "ligand": {"req": True, "type": "SYMBOL"},
        "solvent_model": {"req": False, "type": "IDENT_OR_STRING", "default": "obc2"},
    },
}

ALLOWED_TARGETS = {"local", "kaggle"}
ALLOWED_FORCEFIELDS = {"amber14"}
ALLOWED_EXPORT_FORMATS = {"CSV", "PROVENANCE"}
ALLOWED_VISUALIZE_STYLES = {"sticks", "cartoon", "spheres", "surface", "lines"}
ALLOWED_CONSTRAINTS = {"hbonds", "all_bonds", "none"}


def _suggest_did_you_mean(word: str, possibilities: list[str]) -> str:
    matches = difflib.get_close_matches(word, possibilities, n=1, cutoff=0.5)
    if matches:
        return f". Did you mean '{matches[0]}'?"
    return ""


def parse_quantity(num_str: str, unit_str: str, loc: SourceLocation) -> QuantityValue:
    """Parse a quantity into a Pint Quantity, handling degC offset and ångström."""
    val = float(num_str)
    # Special offset handling for degC: convert directly to kelvin
    if unit_str == "degC":
        kelvin_val = val + 273.15
        pint_q = kelvin_val * ureg.kelvin
    elif unit_str in ("A", "angstrom"):
        pint_q = (val * 1e-10) * ureg.meter
    else:
        try:
            pint_q = val * ureg(unit_str)
        except Exception as e:
            raise MDSLSemanticError(f"Invalid unit '{unit_str}': {e}", loc.filename, loc.line, loc.column) from e

    return QuantityValue(magnitude=val, unit=unit_str, pint_quantity=pint_q, loc=loc)


# --- Semantic Analyzer ---


class SemanticAnalyzer:
    """Performs semantic validation on Lark AST and produces an MDSLProgram."""

    def __init__(self, filename: str | Path | None = None, source_text: str | None = None) -> None:
        self.filename = str(filename) if filename is not None else "<source>"
        self.source_text = source_text
        self.symbols: dict[str, SourceLocation] = {}
        self.symbol_kinds: dict[str, str] = {}  # name -> 'select' | 'compute'
        self._system_count: int = 0  # for multiple-SYSTEM detection
        self.system: SystemBlock | None = None
        self.target: TargetStmt | None = None
        self.prepare_calls: list[FunctionCall] = []
        self.protocol: ProtocolBlock | None = None
        self.selections: dict[str, SelectStmt] = {}
        self.window: WindowStmt | None = None
        self.computes: dict[str, ComputeStmt] = {}
        self.compares: list[CompareStmt] = []
        self.visualizes: list[VisualizeBlock] = []
        self.exports: list[ExportStmt] = []

    def get_loc(self, token_or_tree: Any) -> SourceLocation:
        line = getattr(token_or_tree, "line", None)
        col = getattr(token_or_tree, "column", None)
        if (line is None or col is None) and hasattr(token_or_tree, "meta"):
            line = getattr(token_or_tree.meta, "line", line)
            col = getattr(token_or_tree.meta, "column", col)
        if (line is None or col is None) and hasattr(token_or_tree, "children") and token_or_tree.children:
            first = token_or_tree.children[0]
            line = getattr(first, "line", line)
            col = getattr(first, "column", col)
            if (line is None or col is None) and hasattr(first, "meta"):
                line = getattr(first.meta, "line", line)
                col = getattr(first.meta, "column", col)
        return SourceLocation(
            filename=self.filename,
            line=line if line is not None else 1,
            column=col if col is not None else 1,
        )

    def analyze(self, tree: Tree) -> MDSLProgram:
        """Walk the parse tree, analyze statements, enforce schema rules."""
        if tree.data != "start":
            raise MDSLSemanticError("Expected start symbol at root of AST", self.filename)

        # First pass: collect statements and validate structures
        for child in tree.children:
            if not isinstance(child, Tree):
                continue
            self._analyze_statement(child)

        # Enforce single-SYSTEM rule (6.6 item 1)
        # (tracked via _system_count set during _analyze_system_block)

        # Second pass: validate references, system-wide parameters, symbols
        effective_params = self._resolve_system_parameters()
        self._validate_symbols_and_references()
        self._validate_physical_sanity()

        return MDSLProgram(
            system=self.system,
            target=self.target,
            prepare_calls=self.prepare_calls,
            protocol=self.protocol,
            selections=self.selections,
            window=self.window,
            computes=self.computes,
            compares=self.compares,
            visualizes=self.visualizes,
            exports=self.exports,
            symbols=dict(self.symbols),
            effective_params=effective_params,
        )

    def _analyze_statement(self, tree: Tree) -> None:
        kind = tree.data
        if kind == "system_block":
            self._analyze_system_block(tree)
        elif kind == "target_stmt":
            self._analyze_target_stmt(tree)
        elif kind == "prepare_block":
            self._analyze_prepare_block(tree)
        elif kind == "protocol_block":
            self._analyze_protocol_block(tree)
        elif kind == "select_stmt":
            self._analyze_select_stmt(tree)
        elif kind == "window_stmt":
            self._analyze_window_stmt(tree)
        elif kind == "compute_stmt":
            self._analyze_compute_stmt(tree)
        elif kind == "compare_stmt":
            self._analyze_compare_stmt(tree)
        elif kind == "visualize_block":
            self._analyze_visualize_block(tree)
        elif kind == "export_stmt":
            self._analyze_export_stmt(tree)
        else:
            raise MDSLSemanticError(f"Unknown statement kind: {kind}", self.filename)

    def _analyze_system_block(self, tree: Tree) -> None:
        loc = self.get_loc(tree)
        # 6.6 item 1: only one SYSTEM per file
        self._system_count += 1
        if self._system_count > 1:
            raise MultipleSystemsError(
                "multiple systems are not supported in M1",
                self.filename,
                loc.line,
                loc.column,
            )
        name = str(tree.children[0])
        system = SystemBlock(name=name, loc=loc)

        for prop in tree.children[1:]:
            if not isinstance(prop, Tree):
                continue
            prop_kind = prop.data
            prop_loc = self.get_loc(prop)
            val = str(prop.children[0])
            if prop_kind in ("prop_protein", "prop_ligand", "prop_topology", "prop_trajectory"):
                val = val.strip('"')

            if prop_kind == "prop_protein":
                system.protein = val
                system.prop_locs["protein"] = prop_loc
            elif prop_kind == "prop_ligand":
                system.ligand = val
                system.prop_locs["ligand"] = prop_loc
            elif prop_kind == "prop_forcefield":
                if val != "amber14":
                    raise InvalidValueError(
                        f"Unsupported force field '{val}'. Only 'amber14' is supported in M1.",
                        loc.filename,
                        prop_loc.line,
                        prop_loc.column,
                    )
                system.forcefield = val
                system.prop_locs["forcefield"] = prop_loc
            elif prop_kind == "prop_topology":
                system.topology = val
                system.prop_locs["topology"] = prop_loc
            elif prop_kind == "prop_trajectory":
                system.trajectory = val
                system.prop_locs["trajectory"] = prop_loc

        self.system = system

    def _analyze_target_stmt(self, tree: Tree) -> None:
        loc = self.get_loc(tree)
        target_name = str(tree.children[0])
        if target_name not in ALLOWED_TARGETS:
            suggestion = _suggest_did_you_mean(target_name, list(ALLOWED_TARGETS))
            raise InvalidValueError(
                f"Unknown execution target '{target_name}'{suggestion}",
                self.filename,
                loc.line,
                loc.column,
            )
        self.target = TargetStmt(target=target_name, loc=loc)

    def _analyze_prepare_block(self, tree: Tree) -> None:
        for child in tree.children:
            if isinstance(child, Tree) and child.data == "func_call":
                func_call = self._parse_func_call(child, PREPARE_FUNC_SPECS, "PREPARE")
                self.prepare_calls.append(func_call)

    def _analyze_protocol_block(self, tree: Tree) -> None:
        loc = self.get_loc(tree)
        proto_name = str(tree.children[0])
        stages: list[Stage] = []

        for stage_tree in tree.children[1:]:
            if not isinstance(stage_tree, Tree):
                continue
            stage = self._parse_stage(stage_tree)
            stages.append(stage)

        self.protocol = ProtocolBlock(name=proto_name, stages=stages, loc=loc)

    def _parse_stage(self, tree: Tree) -> Stage:
        loc = self.get_loc(tree)
        kind = tree.data

        if kind == "stage_minimize":
            stage_type = "MINIMIZE"
            stage_name = "MINIMIZE"
            arg_list_tree = tree.children[0] if tree.children else None
        elif kind == "stage_equilibrate":
            stage_ident = str(tree.children[0])
            if stage_ident not in ("NVT", "NPT"):
                suggestion = _suggest_did_you_mean(stage_ident, ["NVT", "NPT"])
                raise UnknownStageError(
                    f"Unknown equilibration stage '{stage_ident}'{suggestion}",
                    self.filename,
                    loc.line,
                    loc.column,
                )
            stage_type = f"EQUILIBRATE_{stage_ident}"
            stage_name = f"EQUILIBRATE {stage_ident}"
            arg_list_tree = tree.children[1] if len(tree.children) > 1 else None
        elif kind == "stage_produce":
            stage_type = "PRODUCE"
            stage_name = "PRODUCE"
            arg_list_tree = tree.children[0] if tree.children else None
        else:
            raise UnknownStageError(f"Unknown stage kind: {kind}", self.filename, loc.line, loc.column)

        specs = STAGE_ARG_SPECS[stage_type]
        args, arg_locs = self._parse_arg_list(arg_list_tree, specs, stage_name, loc)

        # Enforce constraints enum if given
        if "constraints" in args:
            c_val = args["constraints"]
            if c_val not in ALLOWED_CONSTRAINTS:
                c_loc = arg_locs["constraints"]
                suggestion = _suggest_did_you_mean(c_val, list(ALLOWED_CONSTRAINTS))
                raise InvalidValueError(
                    f"Unknown constraint value '{c_val}'{suggestion}",
                    self.filename,
                    c_loc.line,
                    c_loc.column,
                )

        return Stage(stage_type=stage_type, name=stage_name, args=args, arg_locs=arg_locs, loc=loc)

    def _analyze_select_stmt(self, tree: Tree) -> None:
        loc = self.get_loc(tree)
        name = str(tree.children[0])
        query = str(tree.children[1]).strip('"')

        if name in self.symbols:
            prev_loc = self.symbols[name]
            raise DuplicateSymbolError(
                f"Symbol '{name}' already defined at line {prev_loc.line}",
                self.filename,
                loc.line,
                loc.column,
            )

        self.symbols[name] = loc
        self.symbol_kinds[name] = "select"
        self.selections[name] = SelectStmt(name=name, query=query, loc=loc)

    def _analyze_window_stmt(self, tree: Tree) -> None:
        loc = self.get_loc(tree)
        start_q = self._extract_quantity(tree.children[0])
        end_q = self._extract_quantity(tree.children[1])

        # Validate dimensions
        time_dim = ureg.get_dimensionality("[time]")
        if start_q.pint_quantity.dimensionality != time_dim:
            raise DimensionError(
                f"WINDOW start time has dimension {get_dimension_name(start_q.pint_quantity.dimensionality)}, "
                f"expected [time]",
                self.filename,
                start_q.loc.line,
                start_q.loc.column,
            )
        if end_q.pint_quantity.dimensionality != time_dim:
            raise DimensionError(
                f"WINDOW end time has dimension {get_dimension_name(end_q.pint_quantity.dimensionality)}, "
                f"expected [time]",
                self.filename,
                end_q.loc.line,
                end_q.loc.column,
            )

        stride_q = None
        if len(tree.children) > 2 and tree.children[2] is not None:
            stride_q = self._extract_quantity(tree.children[2])
            if stride_q.pint_quantity.dimensionality != time_dim:
                raise DimensionError(
                    f"WINDOW stride has dimension {get_dimension_name(stride_q.pint_quantity.dimensionality)}, "
                    f"expected [time]",
                    self.filename,
                    stride_q.loc.line,
                    stride_q.loc.column,
                )

        self.window = WindowStmt(start=start_q, end=end_q, stride=stride_q, loc=loc)

    def _analyze_compute_stmt(self, tree: Tree) -> None:
        loc = self.get_loc(tree)
        name = str(tree.children[0])

        if name in self.symbols:
            prev_loc = self.symbols[name]
            raise DuplicateSymbolError(
                f"Symbol '{name}' already defined at line {prev_loc.line}",
                self.filename,
                loc.line,
                loc.column,
            )

        func_call_tree = tree.children[1]
        call = self._parse_func_call(func_call_tree, COMPUTE_FUNC_SPECS, "COMPUTE")

        block_avg = None
        if len(tree.children) > 2 and tree.children[2] is not None:
            block_avg = int(str(tree.children[2]))

        self.symbols[name] = loc
        self.symbol_kinds[name] = "compute"
        self.computes[name] = ComputeStmt(name=name, call=call, block_avg=block_avg, loc=loc)

    def _analyze_compare_stmt(self, tree: Tree) -> None:
        loc = self.get_loc(tree)
        # 6.6 item 2: COMPARE is deferred in M1
        raise MDSLSemanticError(
            "COMPARE is not supported in M1",
            self.filename,
            loc.line,
            loc.column,
        )

    def _analyze_visualize_block(self, tree: Tree) -> None:
        loc = self.get_loc(tree)
        out_path = str(tree.children[0]).strip('"')
        props: list[VisualizeProp] = []

        for prop_tree in tree.children[1:]:
            if not isinstance(prop_tree, Tree):
                continue
            p_loc = self.get_loc(prop_tree)
            p_kind = prop_tree.data
            if p_kind == "vis_highlight":
                target = str(prop_tree.children[0])
                style = str(prop_tree.children[1])
                if style not in ALLOWED_VISUALIZE_STYLES:
                    sugg = _suggest_did_you_mean(style, list(ALLOWED_VISUALIZE_STYLES))
                    raise InvalidValueError(
                        f"Unknown visual style '{style}'{sugg}",
                        self.filename,
                        p_loc.line,
                        p_loc.column,
                    )
                props.append(VisualizeProp(prop_type="highlight", target=target, style=style, loc=p_loc))
            elif p_kind == "vis_hbonds":
                target = str(prop_tree.children[0])
                min_occ = float(str(prop_tree.children[1]))
                props.append(VisualizeProp(prop_type="hbonds", target=target, min_occupancy=min_occ, loc=p_loc))
            elif p_kind == "vis_labels":
                labels_on = False
                if prop_tree.children:
                    val = str(prop_tree.children[0])
                    labels_on = val == "ON"
                elif self.source_text and hasattr(prop_tree, "meta") and hasattr(prop_tree.meta, "start_pos") and hasattr(prop_tree.meta, "end_pos"):
                    text_slice = self.source_text[prop_tree.meta.start_pos:prop_tree.meta.end_pos]
                    labels_on = "ON" in text_slice
                props.append(VisualizeProp(prop_type="labels", labels_on=labels_on, loc=p_loc))

        self.visualizes.append(VisualizeBlock(tool="PYMOL", output_path=out_path, props=props, loc=loc))

    def _analyze_export_stmt(self, tree: Tree) -> None:
        loc = self.get_loc(tree)
        out_path = str(tree.children[0]).strip('"')
        ident_list_tree = tree.children[1]
        formats = [str(token) for token in ident_list_tree.children]

        for fmt in formats:
            if fmt not in ALLOWED_EXPORT_FORMATS:
                sugg = _suggest_did_you_mean(fmt, list(ALLOWED_EXPORT_FORMATS))
                raise InvalidValueError(
                    f"Unknown export format '{fmt}'{sugg}",
                    self.filename,
                    loc.line,
                    loc.column,
                )

        self.exports.append(ExportStmt(output_path=out_path, formats=formats, loc=loc))

    def _parse_func_call(
        self,
        tree: Tree,
        allowed_specs: dict[str, dict[str, Any]],
        context: str,
    ) -> FunctionCall:
        loc = self.get_loc(tree)
        func_name = str(tree.children[0])

        if func_name not in allowed_specs:
            sugg = _suggest_did_you_mean(func_name, list(allowed_specs.keys()))
            raise UnknownFunctionError(
                f"Unknown {context} function '{func_name}'{sugg}",
                self.filename,
                loc.line,
                loc.column,
            )

        specs = allowed_specs[func_name]
        arg_list_tree = tree.children[1] if len(tree.children) > 1 else None
        args, arg_locs = self._parse_arg_list(arg_list_tree, specs, func_name, loc)

        return FunctionCall(name=func_name, args=args, arg_locs=arg_locs, loc=loc)

    def _parse_arg_list(
        self,
        arg_list_tree: Tree | None,
        specs: dict[str, dict[str, Any]],
        call_name: str,
        call_loc: SourceLocation | None = None,
    ) -> tuple[dict[str, Any], dict[str, SourceLocation]]:
        args: dict[str, Any] = {}
        arg_locs: dict[str, SourceLocation] = {}

        if arg_list_tree is not None:
            for child in arg_list_tree.children:
                if not isinstance(child, Tree) or child.data != "arg":
                    continue
                arg_loc = self.get_loc(child)
                arg_name = str(child.children[0])
                expr_tree = child.children[1]

                # Check duplicate argument
                if arg_name in args:
                    raise DuplicateArgumentError(
                        f"Duplicate argument '{arg_name}' in call to '{call_name}'",
                        self.filename,
                        arg_loc.line,
                        arg_loc.column,
                    )

                # Check unknown argument
                if arg_name not in specs:
                    sugg = _suggest_did_you_mean(arg_name, list(specs.keys()))
                    raise UnknownArgumentError(
                        f"Unknown argument '{arg_name}' in call to '{call_name}'{sugg}",
                        self.filename,
                        arg_loc.line,
                        arg_loc.column,
                    )

                expected_spec = specs[arg_name]
                val = self._extract_and_validate_value(expr_tree, expected_spec["type"], arg_name, arg_loc)
                args[arg_name] = val
                arg_locs[arg_name] = arg_loc

        # Check required arguments — collect ALL missing, then raise once (6.7 item 4)
        missing = [param for param, spec in specs.items() if spec.get("req", False) and param not in args]
        if missing:
            err_loc = call_loc if call_loc is not None else SourceLocation(self.filename, 1, 1)
            raise MissingRequiredArgumentError(
                f"Missing required argument(s) in call to '{call_name}': {', '.join(missing)}",
                self.filename,
                err_loc.line,
                err_loc.column,
            )

        return args, arg_locs

    def _extract_quantity(self, tree: Tree) -> QuantityValue:
        loc = self.get_loc(tree)
        num_str = str(tree.children[0])
        unit_str = str(tree.children[1])
        return parse_quantity(num_str, unit_str, loc)

    def _extract_and_validate_value(
        self,
        expr_tree: Any,
        expected_type: str,
        arg_name: str,
        loc: SourceLocation,
    ) -> Any:
        # If expr is Tree with data == "quantity"
        is_quantity_tree = isinstance(expr_tree, Tree) and expr_tree.data == "quantity"

        # Check if quantity is expected
        if expected_type.startswith("["):
            # Expected a physical dimension
            expected_dim = ureg.get_dimensionality(expected_type)
            if not is_quantity_tree:
                # Bare number or string provided
                if isinstance(expr_tree, Token) and expr_tree.type in ("NUMBER", "FLOAT", "INT"):
                    raise MissingUnitError(
                        f"Argument '{arg_name}' requires an explicit physical unit (expected dimension {expected_type})",
                        self.filename,
                        loc.line,
                        loc.column,
                    )
                raise DimensionError(
                    f"Argument '{arg_name}' requires a physical quantity with dimension {expected_type}",
                    self.filename,
                    loc.line,
                    loc.column,
                )

            q_val = self._extract_quantity(expr_tree)
            actual_dim = q_val.pint_quantity.dimensionality
            if actual_dim != expected_dim:
                raise DimensionError(
                    f"Argument '{arg_name}' given dimension {get_dimension_name(actual_dim)}, "
                    f"expected {get_dimension_name(expected_dim)}",
                    self.filename,
                    loc.line,
                    loc.column,
                )
            return q_val

        # Non-dimensional expected types
        if is_quantity_tree:
            raise DimensionError(
                f"Argument '{arg_name}' does not accept a physical quantity",
                self.filename,
                loc.line,
                loc.column,
            )

        token_val = str(expr_tree)

        if expected_type == "INT":
            try:
                # Must be an integer >= 0; reject float literals like 5000.5
                if "." in token_val or "e" in token_val.lower():
                    raise ValueError("Float not allowed")
                int_val = int(token_val)
                if int_val < 0:
                    raise ValueError("Must be non-negative")
                return int_val
            except ValueError:
                raise InvalidValueError(
                    f"Argument '{arg_name}' must be an integer >= 0, got '{token_val}'",
                    self.filename,
                    loc.line,
                    loc.column,
                )

        if expected_type == "FLOAT":
            try:
                return float(token_val)
            except ValueError:
                raise InvalidValueError(
                    f"Argument '{arg_name}' must be a number, got '{token_val}'",
                    self.filename,
                    loc.line,
                    loc.column,
                )

        if expected_type == "BOOL":
            if token_val == "true":
                return True
            elif token_val == "false":
                return False
            else:
                raise InvalidValueError(
                    f"Argument '{arg_name}' must be 'true' or 'false', got '{token_val}'",
                    self.filename,
                    loc.line,
                    loc.column,
                )

        if expected_type in ("STRING", "IDENT_OR_STRING", "IDENT", "SYMBOL"):
            return token_val.strip('"')

        return token_val

    def _resolve_system_parameters(self) -> ResolvedParameters | None:
        """Resolve system-wide parameters (cutoff, constraints, hmr) across stages."""
        if self.protocol is None:
            return None

        cutoff_candidates: list[QuantityValue] = []
        constraints_candidates: list[tuple[str, SourceLocation]] = []
        hmr_candidates: list[tuple[bool, SourceLocation]] = []

        for stage in self.protocol.stages:
            if "cutoff" in stage.args:
                cutoff_candidates.append(stage.args["cutoff"])
            if "constraints" in stage.args:
                constraints_candidates.append((stage.args["constraints"], stage.arg_locs.get("constraints", stage.loc)))
            if "hmr" in stage.args:
                hmr_candidates.append((stage.args["hmr"], stage.arg_locs.get("hmr", stage.loc)))

        # Consistency check for cutoff
        if cutoff_candidates:
            first_c = cutoff_candidates[0]
            for c in cutoff_candidates[1:]:
                if not first_c.is_close(c):
                    raise ConflictingStageParameterError(
                        f"Conflicting 'cutoff' values across stages: {first_c.magnitude} {first_c.unit} vs {c.magnitude} {c.unit}",
                        self.filename,
                        c.loc.line,
                        c.loc.column,
                    )
            effective_cutoff = first_c
        else:
            default_q = parse_quantity("1.0", "nm", SourceLocation(self.filename, 1, 1))
            effective_cutoff = default_q

        # Consistency check for constraints
        if constraints_candidates:
            first_cn, _ = constraints_candidates[0]
            for cn, cn_loc in constraints_candidates[1:]:
                if cn != first_cn:
                    raise ConflictingStageParameterError(
                        f"Conflicting 'constraints' values across stages: '{first_cn}' vs '{cn}'",
                        self.filename,
                        cn_loc.line,
                        cn_loc.column,
                    )
            effective_constraints = first_cn
        else:
            effective_constraints = "hbonds"

        # Consistency check for hmr
        if hmr_candidates:
            first_hmr, _ = hmr_candidates[0]
            for hmr, hmr_loc in hmr_candidates[1:]:
                if hmr != first_hmr:
                    raise ConflictingStageParameterError(
                        f"Conflicting 'hmr' values across stages: '{first_hmr}' vs '{hmr}'",
                        self.filename,
                        hmr_loc.line,
                        hmr_loc.column,
                    )
            effective_hmr = first_hmr
        else:
            effective_hmr = False

        return ResolvedParameters(
            cutoff=effective_cutoff,
            constraints=effective_constraints,
            hmr=effective_hmr,
        )

    def _validate_symbols_and_references(self) -> None:
        """Validate that all referenced symbols were defined in SELECT or COMPUTE,
        with correct kinds and definition-before-use ordering (6.6 item 3)."""

        # Arguments in COMPUTE that must be SELECT names
        SELECT_SYMBOL_ARGS = {
            "target", "donor", "acceptor", "group1", "group2", "receptor", "ligand", "align_on"
        }

        # 1. References in COMPUTE statements
        for compute_name, compute_stmt in self.computes.items():
            func_name = compute_stmt.call.name
            specs = COMPUTE_FUNC_SPECS.get(func_name, {})
            for arg_name, val in compute_stmt.call.args.items():
                if specs.get(arg_name, {}).get("type") == "SYMBOL" and val is not None:
                    arg_loc = compute_stmt.call.arg_locs.get(arg_name, compute_stmt.loc)
                    # Undefined check
                    if val not in self.symbols:
                        sugg = _suggest_did_you_mean(val, list(self.symbols.keys()))
                        raise UndefinedSymbolError(
                            f"Undefined symbol '{val}' referenced in argument '{arg_name}' of compute '{compute_name}'{sugg}",
                            self.filename,
                            arg_loc.line,
                            arg_loc.column,
                        )
                    # Definition-before-use check
                    sym_loc = self.symbols[val]
                    if sym_loc.line > compute_stmt.loc.line or (
                        sym_loc.line == compute_stmt.loc.line and sym_loc.column >= compute_stmt.loc.column
                    ):
                        raise WrongSymbolKindError(
                            f"Symbol '{val}' used before its definition in argument '{arg_name}' of compute '{compute_name}'",
                            self.filename,
                            arg_loc.line,
                            arg_loc.column,
                        )
                    # Kind check: these args must be SELECT names
                    if arg_name in SELECT_SYMBOL_ARGS:
                        kind = self.symbol_kinds.get(val)
                        if kind != "select":
                            raise WrongSymbolKindError(
                                f"Argument '{arg_name}' in compute '{compute_name}' must be a SELECT name, but '{val}' is a {kind or 'unknown'} symbol",
                                self.filename,
                                arg_loc.line,
                                arg_loc.column,
                            )

        # 2. References in VISUALIZE blocks
        for vis in self.visualizes:
            for prop in vis.props:
                if prop.prop_type == "highlight" and prop.target is not None:
                    # HIGHLIGHT name must be a SELECT name (6.6 item 3)
                    if prop.target not in self.symbols:
                        sugg = _suggest_did_you_mean(prop.target, list(self.symbols.keys()))
                        raise UndefinedSymbolError(
                            f"Undefined symbol '{prop.target}' referenced in VISUALIZE HIGHLIGHT{sugg}",
                            self.filename,
                            prop.loc.line,
                            prop.loc.column,
                        )
                    sym_loc = self.symbols[prop.target]
                    if sym_loc.line > prop.loc.line or (
                        sym_loc.line == prop.loc.line and sym_loc.column >= prop.loc.column
                    ):
                        raise WrongSymbolKindError(
                            f"Symbol '{prop.target}' used before its definition in VISUALIZE HIGHLIGHT",
                            self.filename,
                            prop.loc.line,
                            prop.loc.column,
                        )
                    kind = self.symbol_kinds.get(prop.target)
                    if kind != "select":
                        raise WrongSymbolKindError(
                            f"HIGHLIGHT argument must be a SELECT name, but '{prop.target}' is a {kind or 'unknown'} symbol",
                            self.filename,
                            prop.loc.line,
                            prop.loc.column,
                        )
                elif prop.prop_type == "hbonds" and prop.target is not None:
                    # SHOW_HBONDS name must be a COMPUTE name from hbond_occupancy (6.6 item 3)
                    if prop.target not in self.symbols:
                        sugg = _suggest_did_you_mean(prop.target, list(self.symbols.keys()))
                        raise UndefinedSymbolError(
                            f"Undefined symbol '{prop.target}' referenced in VISUALIZE SHOW_HBONDS{sugg}",
                            self.filename,
                            prop.loc.line,
                            prop.loc.column,
                        )
                    sym_loc = self.symbols[prop.target]
                    if sym_loc.line > prop.loc.line or (
                        sym_loc.line == prop.loc.line and sym_loc.column >= prop.loc.column
                    ):
                        raise WrongSymbolKindError(
                            f"Symbol '{prop.target}' used before its definition in VISUALIZE SHOW_HBONDS",
                            self.filename,
                            prop.loc.line,
                            prop.loc.column,
                        )
                    kind = self.symbol_kinds.get(prop.target)
                    if kind != "compute":
                        raise WrongSymbolKindError(
                            f"SHOW_HBONDS argument must be a COMPUTE name (hbond_occupancy), but '{prop.target}' is a {kind or 'unknown'} symbol",
                            self.filename,
                            prop.loc.line,
                            prop.loc.column,
                        )
                    # Check it's specifically a hbond_occupancy compute
                    if prop.target in self.computes:
                        c = self.computes[prop.target]
                        if c.call.name != "hbond_occupancy":
                            raise WrongSymbolKindError(
                                f"SHOW_HBONDS argument '{prop.target}' must be a COMPUTE made with hbond_occupancy, not '{c.call.name}'",
                                self.filename,
                                prop.loc.line,
                                prop.loc.column,
                            )
    def _validate_physical_sanity(self) -> None:
        """Check physical value constraints per Section 6.7 item 2.

        Rules (exact limits marked [OPEN] in spec):
        - duration, timestep, save_every, checkpoint_every, cutoff, padding,
          dist_cutoff, pressure  > 0
        - temperature > 0 K (after conversion)
        - concentration >= 0
        - 0 < angle_cutoff <= 180 deg
        """
        POSITIVE_TIME_ARGS = {"duration", "timestep", "save_every", "checkpoint_every"}
        POSITIVE_LENGTH_ARGS = {"cutoff", "padding", "dist_cutoff"}
        POSITIVE_PRESSURE_ARGS = {"pressure"}

        def _check_positive(q: QuantityValue, name: str, label: str) -> None:
            base = q.pint_quantity.to_base_units().magnitude
            if base <= 0:
                raise InvalidValueError(
                    f"{label}: '{name}' must be greater than zero, got {q.magnitude} {q.unit}",
                    self.filename,
                    q.loc.line,
                    q.loc.column,
                )

        def _check_non_negative(q: QuantityValue, name: str, label: str) -> None:
            base = q.pint_quantity.to_base_units().magnitude
            if base < 0:
                raise InvalidValueError(
                    f"{label}: '{name}' must be >= 0, got {q.magnitude} {q.unit}",
                    self.filename,
                    q.loc.line,
                    q.loc.column,
                )

        # Check stages
        if self.protocol:
            for stage in self.protocol.stages:
                label = f"Stage '{stage.name}'"
                for aname, val in stage.args.items():
                    if not isinstance(val, QuantityValue):
                        continue
                    if aname in POSITIVE_TIME_ARGS:
                        _check_positive(val, aname, label)
                    elif aname in POSITIVE_LENGTH_ARGS:
                        _check_positive(val, aname, label)
                    elif aname in POSITIVE_PRESSURE_ARGS:
                        _check_positive(val, aname, label)
                    elif aname == "temperature":
                        # Temperature already converted to kelvin in parse_quantity
                        base_k = val.pint_quantity.to_base_units().magnitude
                        if base_k <= 0:
                            raise InvalidValueError(
                                f"{label}: 'temperature' must be > 0 K, got {val.magnitude} {val.unit}",
                                self.filename,
                                val.loc.line,
                                val.loc.column,
                            )

        # Check PREPARE calls
        for call in self.prepare_calls:
            label = f"PREPARE '{call.name}'"
            for aname, val in call.args.items():
                if not isinstance(val, QuantityValue):
                    continue
                if aname == "padding":
                    _check_positive(val, aname, label)
                elif aname == "concentration":
                    _check_non_negative(val, aname, label)

        # Check COMPUTE calls
        for cname, cstmt in self.computes.items():
            label = f"COMPUTE '{cname}'"
            for aname, val in cstmt.call.args.items():
                if not isinstance(val, QuantityValue):
                    continue
                if aname in POSITIVE_LENGTH_ARGS:
                    _check_positive(val, aname, label)
                elif aname == "angle_cutoff":
                    deg_val = val.to("deg").magnitude
                    if deg_val <= 0 or deg_val > 180:
                        raise InvalidValueError(
                            f"{label}: 'angle_cutoff' must be > 0 deg and <= 180 deg, got {val.magnitude} {val.unit}",
                            self.filename,
                            val.loc.line,
                            val.loc.column,
                        )


def analyze(
    tree: Tree,
    filename: str | Path | None = None,
    source_text: str | None = None,
) -> MDSLProgram:
    """Analyze a Lark parse tree and return a fully validated MDSLProgram."""
    analyzer = SemanticAnalyzer(filename=filename, source_text=source_text)
    return analyzer.analyze(tree)


def analyze_source(source_text: str, filename: str | Path | None = None) -> MDSLProgram:
    """Parse and semantically analyze MDSL source text."""
    from mdsl.parser import parse

    tree = parse(source_text, filename=filename)
    return analyze(tree, filename=filename, source_text=source_text)
