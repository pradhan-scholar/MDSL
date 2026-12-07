"""MDSL Command Line Interface using Typer and Rich."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path
from typing import Optional

import typer
from rich.console import Console
from rich.panel import Panel
from rich.table import Table

from mdsl.codegen_local import MDSLCompileError, compile_file
from mdsl.linter import ALL_RULES, MissingInputFileError, lint_program, lint_source
from mdsl.parser import MDSLEncodingError, MDSLSyntaxError, read_source_file
from mdsl.prepare import check_run_stack, get_doctor_report, validate_run_inputs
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
_USER_ERRORS = (MDSLSyntaxError, MDSLSemanticError, MDSLEncodingError, MissingInputFileError, MDSLCompileError)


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
    file: Path = typer.Argument(..., help="Path to .mdsl file", exists=True, dir_okay=False, readable=True),
    target: Optional[str] = typer.Option(
        None,
        "--target",
        "-t",
        help="Override TARGET declared in file (local or kaggle)",
    ),
    output_dir: Optional[Path] = typer.Option(
        None,
        "--output-dir",
        "-o",
        help="Directory to write generated script (defaults to current directory)",
    ),
) -> None:
    """Compile MDSL protocol to a standalone target script."""
    try:
        content = read_source_file(file)
        program = analyze_source(content, filename=file)
        diags = lint_program(program, filename=file, require_files=False)
        for d in diags:
            if d.severity == "WARNING":
                err_console.print(
                    f"[yellow][{d.rule_id}] [WARNING][/yellow] {d.filename}:{d.line}:{d.column}: {d.message}"
                )
        out_path = compile_file(file, output_dir=output_dir, target_override=target)
        console.print(f"[bold green]Compiled[/bold green]: {out_path}")
    except _USER_ERRORS as e:
        err_console.print(f"[bold red]Error[/bold red]: {e}")
        raise typer.Exit(code=1) from None
    except Exception as e:
        err_console.print(f"[bold red]Unexpected Error[/bold red]: {e}")
        raise typer.Exit(code=1) from None


@app.command(name="run")
def run_cmd(
    file: Path = typer.Argument(..., help="Path to .mdsl file", exists=True, dir_okay=False, readable=True),
    target: Optional[str] = typer.Option(
        None,
        "--target",
        "-t",
        help="Override TARGET declared in file (local or kaggle)",
    ),
    seed: Optional[int] = typer.Option(
        None,
        "--seed",
        help="Override integrator RNG seed (default: 42)",
    ),
    platform: Optional[str] = typer.Option(
        None,
        "--platform",
        help="OpenMM platform override (CUDA, OpenCL, CPU, Reference)",
    ),
    resume: bool = typer.Option(
        False,
        "--resume",
        help="Resume production from last saved checkpoint_state.xml",
    ),
    output_dir: Optional[Path] = typer.Option(
        None,
        "--output-dir",
        "-o",
        help="Working directory for generated script and mdsl_out/ (defaults to current directory)",
    ),
) -> None:
    """Compile and execute an MDSL simulation locally."""
    try:
        content = read_source_file(file)
        program = analyze_source(content, filename=file)
        diags = lint_program(program, filename=file, require_files=False)
        for d in diags:
            if d.severity == "WARNING":
                err_console.print(
                    f"[yellow][{d.rule_id}] [WARNING][/yellow] {d.filename}:{d.line}:{d.column}: {d.message}"
                )
        script_path = compile_file(file, output_dir=output_dir, target_override=target)
        validate_run_inputs(program, file)
    except _USER_ERRORS as e:
        err_console.print(f"[bold red]Error[/bold red]: {e}")
        raise typer.Exit(code=1) from None
    except Exception as e:
        err_console.print(f"[bold red]Unexpected Error[/bold red]: {e}")
        raise typer.Exit(code=1) from None

    ok, issues, hint = check_run_stack()
    if not ok:
        for issue in issues:
            err_console.print(f"[bold red]Missing/broken run dependency[/bold red]: {issue}")
        err_console.print(hint)
        raise typer.Exit(code=1)

    cmd: list[str] = [sys.executable, str(script_path.resolve())]
    if seed is not None:
        cmd.extend(["--seed", str(seed)])
    if platform is not None:
        cmd.extend(["--platform", platform])
    if resume:
        cmd.append("--resume")

    run_cwd = output_dir if output_dir is not None else Path.cwd()
    proc = subprocess.run(cmd, cwd=str(run_cwd))
    raise typer.Exit(code=proc.returncode)


@app.command(name="doctor")
def doctor_cmd() -> None:
    """Check Python environment, run-stack packages, OpenMM platforms, and stage readiness."""
    report = get_doctor_report()
    console.print(f"[bold]Python:[/bold] {report.python_version}")
    console.print(f"[bold]Platform:[/bold] {report.platform_info}")

    pkg_table = Table(title="MDSL Environment & Run Stack")
    pkg_table.add_column("Package", style="bold cyan")
    pkg_table.add_column("Status", style="bold")
    pkg_table.add_column("Version")
    pkg_table.add_column("Details")
    for pkg in report.packages:
        status_str = "[green]installed[/green]" if pkg.installed else "[red]missing[/red]"
        pkg_table.add_row(pkg.name, status_str, pkg.version or "-", pkg.error or "")
    console.print(pkg_table)

    if report.openmm_platforms:
        plat_str = ", ".join(f"{name} (speed={speed})" for name, speed in report.openmm_platforms)
        console.print(f"[bold]OpenMM Platforms:[/bold] {plat_str}")
    else:
        console.print("[bold]OpenMM Platforms:[/bold] [yellow]none detected[/yellow]")

    stage_table = Table(title="M2a Stage Readiness")
    stage_table.add_column("Stage", style="bold")
    stage_table.add_column("Ready")
    stage_table.add_column("Notes")
    for stage_name, (ready, note) in report.stages.items():
        r_str = "[green]YES[/green]" if ready else "[red]NO[/red]"
        stage_table.add_row(stage_name, r_str, note)
    console.print(stage_table)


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
