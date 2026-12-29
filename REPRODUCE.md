# Reproduction guide

The workflow is a research prototype for a small real molecule with an even electron count, a closed-shell solution and a positive HOMO–LUMO gap. The full SCF object comes from [PySCF RHF](https://pyscf.org/_modules/pyscf/scf/hf.html). Only its two-electron effective-potential call is replaced during a reduced run. The run continues with canonical closed-shell [MP2](https://pyscf.org/pyscf_api_docs/pyscf.mp.html). There is no DFT grid, density fitting in the RHF step, CUDA execution, molecular dynamics, force or frequency implementation.

## Build

The reference environment uses 64-bit CPython 3.12, PySCF 2.15.1, Windows x86-64, and Zig's Clang 19.1.7. Dependencies are pinned in [requirements.txt](requirements.txt). Follow [PySCF's installation guide](https://pyscf.org/user/install.html) for platform support. Use a separate environment. No external data fetch is needed for the calculations once dependencies are installed.

```sh
python -m pip install --prefer-binary -r requirements.txt
python -B build.py
python -B point.py --example water --check
python -B point.py --example benzene --rhf-only --check
python -B point.py --example rotated_benzene --check
python -B point.py --example ethane30 --basis cc-pvtz --check
python -B point.py --complex s66_02 --fragment AB --check
```

Put `zig` on PATH, or set `CC` to a single path to a GCC/Clang-compatible C compiler. The build defaults to `cc` if neither is supplied. Compilation creates `work/quartets.dll` and `post/work/fold.dll` on Windows, or `.so` files on other systems. Both libraries are needed for the complete workflow. Build time is outside the molecular clock. Only use a PySCF/libcint build with compatible integer sizes, real spherical AO conventions, and the indicated C entry points. The backend uses a private C interface and the standard 32-bit shell indexing convention. Rebuild on a new platform and validate before trusting timings.

## Own molecule

Give one standard XYZ frame, with atom count, comment and coordinates in Å. For example, use `water.xyz` containing the following five lines.

```text
3
illustrative water geometry in angstrom
O 0 0 0
H 0 0.758 0.586
H 0 -0.758 0.586
```

```sh
python -B point.py --xyz water.xyz --basis cc-pvdz --check
python -B point.py --xyz water.xyz --basis cc-pvdz --method native
python -B point.py --xyz water.xyz --rhf-only --method full --no-align
```

- `--method native` supplies the reference. `canonical` accelerates the RHF stage with the conventional post-HF step. `full` uses both stages. `--check` performs a separate reference run and a four-center Fock check on the caller's original axes. A failed check returns status 2. `--rhf-only` omits all MP2 work. `--charge` specifies total molecular charge. `--gtol` can tighten the orbital-gradient target. `--core` sets the logical processor for this process only.
- `--no-align` skips the optional axis recovery. `--unlabelled` suppresses the symmetry label supplied with a built-in example. Only supply `--symmetry` for a known compatible Abelian subgroup of the input. The automatic route can reject an unsupported representation or a noninvariant density. Look for `detail.local_reason`, `fallback`, and `post` in the JSON. A fallback carrying `-fallback` in the post selector concerns the correlation step.
- The optional `--max-map-mb` threshold in decimal megabytes controls one packed array. A zero cap exercises the conventional RHF fallback. Sufficient additional RAM is needed for the SCF solver, integral workspaces and post-HF step. `--check` is limited to small in-core cases. The reference molecular setup uses ordinary library defaults except as specified in [PROTOCOL.md](PROTOCOL.md).
- Interpret `rhf`, `corr`, `os`, `ss` and `total` in Hartree. `total` equals `rhf+corr`. Timings are seconds inside the current Python process. The command-line check keeps a state for independent evaluation. Use the benchmark driver, with state retention disabled, to reproduce the formal timing boundary.

## Repeat the comparisons

Check that the machine is free of competing work. Choose the same permitted logical CPU for all commands. The measurements use logical CPU 4, one numerical thread and a fixed integral cap. Other machines may require a different `--core`. The benchmark guard checks available memory, common training jobs, model runners and, on Windows when available, graphics memory usage. It does not export process commands. It can stop a block when the machine becomes busy. Set `RHF_BUSY_PATTERN` to identify additional local jobs. This check is supplementary to the user's own scheduling rules.

```sh
python -B validate.py repeat_validation --core 4
python -B bench.py repeat_main --panel main --cycles 2 --core 4
python -B bench.py repeat_parts --panel parts --cycles 1 --core 4 --cases methane square benzene rotated_benzene ethane30 distorted_benzene
python -B bench.py repeat_compact --panel compact --cycles 3 --core 4 --cases methane benzene rotated_benzene ethane00 ethane30 ethane60
python -B interactions.py repeat_s66 --rounds 6 --core 4
```

Use a fresh record name each time. A completed result is never overwritten. For a partially completed timing panel, add `--resume` to the same command using the same sources, libraries, CPU and options. Checkpoints live under `work/`. A new process rewarms the next case before it continues. Timing samples must not be compared across different CPUs, thresholds or Hamiltonians.

The validation, timing and interactions records include the source digests for the inputs they used. With results present, the following commands recompute pair order, medians, component errors, checks on the recorded interval certificates and source digests. They only need the standard library and do not repeat the chemistry.

```sh
python -B audit.py
python -B audit.py --csv
```

The scripts record numerical evidence, not a rigorous bound on floating-point error. [METHOD.md](METHOD.md) gives the derivation and limitations in Chinese. [NOTICE.md](NOTICE.md) describes source data and attribution.

### Host isolation used for the replacement panels

The [timing history](TIMING-HISTORY.md) explains the additional check. Ordinary one-molecule commands do not set process policy for the machine. For formal benchmarking reserve an idle host. The default benchmark code checks memory and common compute jobs. To enforce the stronger check, set `RHF_STRICT_HOST=1` in the child process environment. Set `RHF_RESIDENT_PIDS` to the comma-separated process IDs of confirmed idle Python services, if any, and `RHF_IDLE_CONTEXT_PIDS` to confirmed desktop or idle graphics context IDs, if any. The default for either list is empty. An unrelated worker must never be added just to bypass the check. Recheck the lists on a new session. The values are not stored in benchmark data.

After building the two standard kernels, the replacement for the last three main inputs uses the following additional specification. For a new independent reproduction it is sufficient to do the ten inputs as a single clean panel.

```sh
python -B bench.py repeat_ethane --panel main --cycles 2 --core 4 --cases ethane00 ethane30 ethane60
```

### Partial shell reuse

For the optional [partial-match experiment](FRAGMENTS.md) build one additional C library. This arm keeps the whole density, even in a partially matched frame.

```sh
python -B build_fragment.py
python -B fragment.py --example distorted_benzene --check --core 4
python -B fragment.py --xyz water.xyz --basis cc-pvdz --check --core 4
python -B fragment_measure.py repeat_partial --core 4
```

`fragment.py` returns the selected frame, atom permutation tables and predicted counts under `detail.fragment` when successful. The value -1 means the corresponding atom has no image. A selection failure is recorded under `fragment_fallback`. It triggers the conventional full-molecule route with ordinary correlation. The energy comparison never uses an isolated-fragment approximation. The partial timing driver tests arbitrary, non-projected densities against PySCF on original axes. The standard-library audit uses [a cycle calculation](count_certificate.py) to verify the recorded counts without calling the integral library.

### Directly compact assembly

See the [one-pass protocol](FUSED.md). For this comparison, use the three-arm driver below in place of the original two-arm `repeat_compact` command. It includes all the same molecules, all six orders of the three arms, and a separate entrywise check. The smaller table is built directly in the `fused` arm.

```sh
python -B build_fragment.py --fused
python -B fused.py --example benzene --max-map-mb 1 --check --core 4
python -B fused_measure.py repeat_fused --core 4
```

### Constrained scans

The [three-frame protocol](PREFIX.md) compares four ways of handling the same fixed nuclei, using fresh electronic solutions throughout. The driver accepts an ordered list of XYZ files with the same elements in the same order. It detects stationary atoms by equality of coordinates.

```sh
python -B build_fragment.py --prefix
python -B prefix.py --example donor_H --check --core 4
python -B prefix_measure.py repeat_prefix --core 4
```
