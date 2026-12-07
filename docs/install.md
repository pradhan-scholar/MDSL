# MDSL Installation Guide

MDSL separates its **core compiler/CLI** (pure Python, no C++ compiler or GPU required) from the **simulation run stack** (`openmm` + `pdbfixer`, checked lazily by `mdsl run` and `mdsl doctor`).

---

## 1. Core CLI (`check`, `lint`, `compile`, `provenance`)

Works on Windows, macOS, and Linux with Python 3.11–3.14 via plain `pip`:

```bash
pip install -e ".[dev]"
```

Verify without installing OpenMM:

```bash
mdsl check examples/minimal_protein.mdsl
mdsl compile examples/minimal_protein.mdsl
```

---

## 2. Local Simulation Run Stack (M2a: Protein-Only)

### Recommended Route on Windows: Miniforge (`conda-forge` via `mamba`, Python 3.12)

1. Install [Miniforge](https://conda-forge.org/download/) for the current user and open **Miniforge Prompt**.
2. Create the run environment with Python 3.12:
   ```bash
   mamba create -n mdsl-run -c conda-forge --override-channels python=3.12 openmm pdbfixer -y
   ```
3. **Hardware note for older x86-64 CPUs (pre-SSE4.2 / pre-`X86_V2`, e.g. Core 2 Duo):**
   `numpy >= 2.2` binary builds require `X86_V2` instructions and fail on import (`RuntimeError: NumPy was built with baseline optimizations: (X86_V2)`). Pin `numpy<2.2` in the Python 3.12 environment:
   ```bash
   mamba install -n mdsl-run -c conda-forge --override-channels "numpy<2.2" -y
   ```
   *(Newer CPUs with SSE4.2/AVX do not need this pin.)*
4. Install `mdsl` into the same environment and verify with `mdsl doctor`:
   ```bash
   mamba activate mdsl-run
   pip install -e .
   mdsl doctor
   ```

### Alternative Route (`pip`, Modern CPUs Only)

On machines with `X86_V2`+ CPUs (or Linux), the M2a protein-only run extra can also be installed with `pip`:

```bash
pip install -e ".[run]"
mdsl doctor
```

---

## 3. Performance Expectation on Small CPUs

In the Step 0 Windows environment spike (`docs/m2_env_spike.md`) on a 2-core CPU (`Intel Core 2 Duo T6670 @ 2.20 GHz`), solvated crambin (`1CRN`, 7,847 atoms) ran at **~0.86 ns/day**.

- **Local CPU runs** are intended for smoke tests, energy minimization, and short equilibration.
- **Multi-nanosecond production runs** should use a CUDA/OpenCL GPU or the **Kaggle GPU target (M3, planned)**.
