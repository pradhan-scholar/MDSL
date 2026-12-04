"""MDSL Command Line Interface using Typer and Rich."""

from __future__ import annotations

from pathlib import Path
from typing import Optional

import typer
from rich.console import Console
from rich.panel import Panel
from rich.table import Table

from mdsl.linter import ALL_RULES, MissingInputFileError, lint_source
from mdsl.parser import MDSLEncodingError, MDSLSyntaxError, read_source_file
from mdsl.provenance import write_provenance_file
from mdsl.semantics import MDSLSemanticError, analyze_source

app = typer.Typer(
    name="mdsl",
    help="MDSL: Molecular Dynamics Domain-Specific Language CLI",
    add_completion=False,
    no_args_is_help=True,
)

console = Console()
err_console = Console(stderr=True)

# Exceptions that should produce a clean one-line error message (Section 6.7)
_USER_ERRORS = (MDSLSyntaxError, MDSLSemanticError, MDSLEncodingError, MissingInputFileError)


@app.command(name="check")
def check(
    file: Path = typer.Argument(..., help="Path to .mdsl file", exists=True, dir_okay=False, readable=True),
    require_files: bool = typer.Option(
        False,
        "--require-files",
        help="Require referenced input files to exist on the filesystem",
    ),
) -> None:
    """Parse and semantically validate an MDSL protocol script."""
    try:
        content = read_source_file(file)
        analyze_source(content, filename=file)

        if require_files:
            # Run linter's file existence check
            lint_source(content, filename=file, require_files=True)

        console.print(f"[bold green]OK[/bold green]: {file} passed syntactic and semantic validation.")
    except _USER_ERRORS as e:
        err_console.print(f"[bold red]Error[/bold red]: {e}")
        raise typer.Exit(code=1) from None
    except Exception as e:
        err_console.print(f"[bold red]Unexpected Error[/bold red]: {e}")
        raise typer.Exit(code=1) from None


@app.command(name="lint")
def lint(
    file: Optional[Path] = typer.Argument(None, help="Path to .mdsl file", dir_okay=False),
    require_files: bool = typer.Option(
        False,
        "--require-files",
        help="Require referenced input files to exist on the filesystem",
    ),
    list_rules: bool = typer.Option(
        False,
        "--list-rules",
        help="List all physics linter rules and exit",
    ),
) -> None:
    """Run the pre-flight physics linter on an MDSL protocol script."""
    if list_rules:
        table = Table(title="MDSL Pre-Flight Physics Linter Rules (M1)")
        table.add_column("Rule ID", style="bold cyan", width=10)
        table.add_column("Severity", style="bold", width=10)
        table.add_column("Status", width=12)
        table.add_column("Name & Description")

        for r in ALL_RULES:
            sev_color = "red" if r.severity == "ERROR" else "yellow"
            status_style = "green" if r.status == "implemented" else "dim italic"
            desc = r.description
            if r.status == "deferred" and r.deferred_reason:
                desc += f"\n[dim italic]Reason: {r.deferred_reason}[/dim italic]"
            table.add_row(
                r.rule_id,
                f"[{sev_color}]{r.severity}[/{sev_color}]",
                f"[{status_style}]{r.status}[/{status_style}]",
                desc,
            )
        console.print(table)
        raise typer.Exit(code=0)

    if file is None:
        err_console.print("[bold red]Error[/bold red]: Missing required argument 'FILE'.")
        raise typer.Exit(code=1)

    if not file.is_file():
        err_console.print(f"[bold red]Error[/bold red]: File '{file}' not found.")
        raise typer.Exit(code=1)

    try:
        content = read_source_file(file)
        diagnostics = lint_source(content, filename=file, require_files=require_files)
    except _USER_ERRORS as e:
        err_console.print(f"[bold red]Error[/bold red]: {e}")
        raise typer.Exit(code=1) from None
    except Exception as e:
        err_console.print(f"[bold red]Unexpected Error[/bold red]: {e}")
        raise typer.Exit(code=1) from None

    if not diagnostics:
        console.print(f"[bold green]OK[/bold green]: {file} passed all pre-flight physics checks.")
        raise typer.Exit(code=0)

    has_error = False
    for d in diagnostics:
        sev_color = "red" if d.severity == "ERROR" else "yellow"
        if d.severity == "ERROR":
            has_error = True

        header = f"[{sev_color} bold][{d.rule_id}] [{d.severity}][/{sev_color} bold] {d.filename}:{d.line}:{d.column}"
        body = f"{d.message}\n[dim]Rationale:[/dim] {d.rationale}\n[bold]Suggested fix:[/bold] {d.suggested_fix}"
        console.print(Panel(body, title=header, border_style=sev_color, expand=False))

    if has_error:
        raise typer.Exit(code=1)
    else:
        raise typer.Exit(code=0)


@app.command(name="compile")
def compile_cmd(
    file: Path = typer.Argument(..., help="Path to .mdsl file", dir_okay=False),
) -> None:
    """Compile MDSL protocol to target script (Not implemented in M1)."""
    err_console.print("not implemented in M1")
    raise typer.Exit(code=1)


@app.command(name="run")
def run_cmd(
    file: Path = typer.Argument(..., help="Path to .mdsl file", dir_okay=False),
) -> None:
    """Execute MDSL simulation or analysis (Not implemented in M1)."""
    err_console.print("not implemented in M1")
    raise typer.Exit(code=1)


@app.command(name="provenance")
def provenance_cmd(
    file: Path = typer.Argument(..., help="Path to .mdsl file", exists=True, dir_okay=False, readable=True),
    output: Optional[Path] = typer.Option(
        None,
        "--output",
        "-o",
        help="Optional path for output .provenance.json file",
    ),
) -> None:
    """Generate provenance sidecar (*.provenance.json) for an MDSL script."""
    try:
        out_path = write_provenance_file(file, output_path=output)
        console.print(f"[bold green]Provenance generated[/bold green]: {out_path}")
    except Exception as e:
        err_console.print(f"[bold red]Error generating provenance[/bold red]: {e}")
        raise typer.Exit(code=1) from None


if __name__ == "__main__":
    app()
