"""MDSL Parser implementation using Lark."""

from __future__ import annotations

import importlib.resources
from pathlib import Path
from typing import Literal

from lark import Lark, LarkError, Tree, UnexpectedCharacters, UnexpectedEOF, UnexpectedToken


class MDSLSyntaxError(Exception):
    """Raised when an MDSL script fails syntactic parsing."""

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
        full_msg = f"{self.filename}:{self.line}:{self.column}: syntax error: {message}"
        super().__init__(full_msg)


class MDSLEncodingError(Exception):
    """Raised when a source file is not valid UTF-8 (Section 6.7 item 1)."""

    def __init__(self, path: str | Path) -> None:
        self.path = str(path)
        super().__init__(
            f"File '{self.path}' is not valid UTF-8. "
            "Please save it as UTF-8 (without UTF-16 or other encodings)."
        )


def load_grammar_text() -> str:
    """Load the Lark grammar from package data with UTF-8 encoding."""
    ref = importlib.resources.files("mdsl").joinpath("grammar.lark")
    with ref.open("r", encoding="utf-8") as f:
        return f.read()


def create_parser(parser_type: Literal["lalr", "earley"] = "lalr") -> Lark:
    """Create a Lark parser instance.

    'lalr' uses the contextual lexer for production speed.
    'earley' uses explicit ambiguity mode as a test oracle.
    """
    grammar = load_grammar_text()
    if parser_type == "lalr":
        return Lark(
            grammar,
            parser="lalr",
            lexer="contextual",
            propagate_positions=True,
            start="start",
        )
    elif parser_type == "earley":
        return Lark(
            grammar,
            parser="earley",
            ambiguity="explicit",
            propagate_positions=True,
            start="start",
        )
    else:
        raise ValueError(f"Unsupported parser_type: {parser_type}. Expected 'lalr' or 'earley'.")


_LALR_PARSER: Lark | None = None
_EARLEY_PARSER: Lark | None = None


def get_parser(parser_type: Literal["lalr", "earley"] = "lalr") -> Lark:
    """Return a cached Lark parser instance."""
    global _LALR_PARSER, _EARLEY_PARSER
    if parser_type == "lalr":
        if _LALR_PARSER is None:
            _LALR_PARSER = create_parser("lalr")
        return _LALR_PARSER
    elif parser_type == "earley":
        if _EARLEY_PARSER is None:
            _EARLEY_PARSER = create_parser("earley")
        return _EARLEY_PARSER
    else:
        raise ValueError(f"Unsupported parser_type: {parser_type}")


def parse(
    source_text: str,
    filename: str | Path | None = None,
    parser_type: Literal["lalr", "earley"] = "lalr",
) -> Tree:
    """Parse MDSL source text into a Lark Tree.

    Translates Lark syntax exceptions into user-friendly MDSLSyntaxError diagnostics.
    """
    parser = get_parser(parser_type)
    try:
        return parser.parse(source_text)
    except UnexpectedToken as ut:
        # 6.7 item 11: empty token at EOF -> "unexpected end of file"
        tok_val = ut.token.value if ut.token is not None else ""
        if tok_val == "" or ut.token.type == "$END":
            msg = "unexpected end of file"
        else:
            msg = f"Unexpected token '{tok_val}'"
            if ut.expected:
                msg += f", expected one of: {', '.join(sorted(ut.expected))}"
        raise MDSLSyntaxError(
            message=msg,
            filename=filename,
            line=ut.line,
            column=ut.column,
        ) from None
    except UnexpectedCharacters as uc:
        raise MDSLSyntaxError(
            message=f"Unexpected character '{uc.char}'",
            filename=filename,
            line=uc.line,
            column=uc.column,
        ) from None
    except UnexpectedEOF as ue:
        # 6.7 item 11: EOF -> clear message
        raise MDSLSyntaxError(
            message="unexpected end of file",
            filename=filename,
            line=getattr(ue, "line", 1),
            column=getattr(ue, "column", 1),
        ) from None
    except LarkError as le:
        raise MDSLSyntaxError(
            message=str(le),
            filename=filename,
            line=getattr(le, "line", 1),
            column=getattr(le, "column", 1),
        ) from None


def read_source_file(path: str | Path) -> str:
    """Read an MDSL source file, handling UTF-8 BOM and CRLF line endings.

    Section 6.7 item 1: accepts UTF-8 with or without BOM, LF or CRLF.
    Raises MDSLEncodingError with a one-line message if file is not valid UTF-8.
    Never raises a bare Python UnicodeDecodeError traceback.
    """
    file_path = Path(path)
    raw = file_path.read_bytes()
    # Strip UTF-8 BOM if present
    if raw.startswith(b"\xef\xbb\xbf"):
        raw = raw[3:]
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError:
        raise MDSLEncodingError(path) from None
    # Normalise CRLF -> LF
    return text.replace("\r\n", "\n").replace("\r", "\n")


def parse_file(
    path: str | Path,
    parser_type: Literal["lalr", "earley"] = "lalr",
) -> Tree:
    """Read an MDSL file (UTF-8, BOM-safe, CRLF-safe) and parse it."""
    content = read_source_file(path)
    return parse(content, filename=path, parser_type=parser_type)


def count_ambiguities(tree: Tree) -> int:
    """Count ambiguity nodes in an Earley parse tree."""
    count = 1 if tree.data == "_ambig" else 0
    for child in tree.children:
        if isinstance(child, Tree):
            count += count_ambiguities(child)
    return count

