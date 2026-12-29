# Timing history and exclusion rule

The publication log separates data quality, molecular accuracy and wall-clock performance. Dates and times here are 29 December 2026 UTC. [Protocol](PROTOCOL.md) · [Validation](VALIDATION.md) · [Original timing archive](results/main.json).

## Observed complication

An unrelated GPU process began at 06:48:13, after our second batch had started. The first guard matched known worker names, checked free RAM and refused a graphics-memory reading above 1,450 MiB. A different launcher with a smaller graphics allocation passed that filter. The job was detected by inspecting active engine ownership. We stopped the ablation in progress. The first 4.70× whole-list aggregate was flagged publicly in [the qualification commit](https://github.com/ShokouP/Sk-pyscf-rhf/commit/856e3e9acba07b9b8841aa7ddc6b286f2af9ce04). It is not used as a clean estimate.

- The first seven main inputs finished by 06:47:28. A separate earlier interruption on rotated benzene was identified at the time. That four-arm block is in `interrupted` and excluded. The affected slot was repeated after fresh warm-up.
- In the [first panel](results/main.json), ethane00 rounds 4–7 (zero-based) and all rounds of ethane30 and ethane60 overlapped the later process. All three ethane inputs are excluded in their entirety, including the four earlier non-overlapping slots. This avoids choosing individual times after observing them.
- The [first S66 panel](results/s66.json) overlapped the process and is excluded in full. The incomplete ablation is not part of any reported estimate. The original [validation records](results/validation.json) predate the later job. The core calculation does not use a GPU.

## Status at close

The replacement runs were not completed. The [final report](RESULTS.md) uses just the seven eligible main inputs. The ten-case 4.70× aggregate remains withdrawn. No S66 timings enter the performance claim.

## Replacement policy specified before the stop

Repeat all three ethane cases, all five S66 systems including validation, and the ablation from the beginning. Use the same CPU, affinity, binary hashes, software versions, precision and thresholds. The stricter host guard is external to each timed region. Before each molecular job it checks for unrecognized Python workers and GPU contexts, in addition to the block checks. The host operator identifies pre-existing idle services and desktop contexts. Hardware checks cannot certify the absence of all operating-system activity between samples.

Only the first seven cases from the initial main panel are eligible for the combined total. `audit.py --csv` marks superseded records `exclude_overlap`. Raw records remain subject to numerical and order checks even when their timing is not used. Identifiers and command lines of unrelated tasks are not included. The original versions of changed timing support scripts are preserved in `editions/` by their SHA-256 digests. The numerical RHF and MP2 kernels are unchanged by this guard correction.
