# Exact computations for the order-23 determinant upper bound

This package accompanies Yuta Kawakami's *An upper bound for the determinant of a sign matrix of order 23*. For a sign matrix (X), the unit is `abs(det(X))/2**22`. The inclusive cutoffs are 679,500,000 for ordinary row Grams and 668,500,000 for a single exceptional pair of value −5. Both branches have zero realizations at their cutoff or above.

## Recheck the exclusion of every recorded square candidate

Use Python 3.10 or newer, with assertions enabled, and a C++17 compiler supporting 128-bit integers and POSIX threads. The package uses the Python standard library. The commands below run offline on macOS or Linux. Set `CXX` to select a compiler. Run from the repository root.

```sh
python3 -B replay.py signs ordinary --workers 4
python3 -B replay.py signs negative --workers 4
```

Each command checks the sign-column implementation on the realizable Gram of the matrix with −1 on the diagonal and +1 elsewhere. It then decodes each archived Gram, recomputes all leading minors and the exact determinant, and repeats its recorded local or sign-column exclusion. This distinction matters because some early sign proofs also admit a Hilbert-symbol obstruction. Use `audit` in place of `signs` for determinants and the recorded local obstructions only.

| Case | Square keys | Local obstruction | Sign search | Twin moments | Conditional moments |
|---|---:|---:|---:|---:|---:|
| Ordinary | 6,456 | 5,177 | 1,262 | 16 | 1 |
| One −5 pair | 5,266 | 4,002 | 1,252 | 12 | 0 |

## Regenerate the candidates

Use a new output directory for each seed run. The following commands compute the integer block determinant for each allowed partition and connection profile and perform the complete order-22 search.

```sh
python3 -B replay.py seeds ordinary work/ordinary
python3 -B replay.py seeds negative work/negative
```

After generating the seeds, run `python3 -B boundary_control.py work/ordinary work/negative` to test the first boundary minor of each case against all 4,194,304 labelled borders. The control enumerates by a Gray code and evaluates the exact Schur complement directly. It compares both the set of all above-threshold scores and the canonical square-key set with the production boundary search. Only the final labelling of square candidates is shared. The independent score computation evaluates every border. [Control results](records/boundary-control.json)

The ordinary branch gives 671 full roots and 453 boundary minors. The marked branch gives 51,805 and 1. The input-file digests are in [verification.json](records/verification.json).

```sh
python3 -B replay.py closure ordinary work/ordinary --workers 4 --seconds 3600
python3 -B replay.py closure negative work/negative --workers 4 --seconds 3600
```

Repeat a closure command on the same directory while it reports `finished: false` and returns exit status 2. A timed run finishes the current batch and writes a consistent checkpoint. Exit status 0 for closure requires an empty queue and equality of every (normalized squared determinant, packed Gram key) pair with the reference set. An unexpected pair fails even a partial run. Each invocation reopens the journal in its own output directory. Allow the current batch to checkpoint when stopping. A crash that leaves an uncommitted suffix is reported rather than silently accepted. Run only one writer per case directory. Full runs require substantial disk space and RAM. The historic traversals expanded 53,667,151 and 250,862,454 cores, respectively. A binary core occupies 32 bytes on disk before in-memory indexing. The oriented traversal can visit different intermediate sets from earlier programs.

## Data and provenance

The two text lists give exact integer Gram scores `det(G)/4**22` and 64-character packed keys. The 253 lower-triangle positions are stored as low-to-high bits in four consecutive 64-bit words. The negative case marks the edge (0,1) and uses the high flag bit in the last word. The decoder restores −5 at that pair. The JSON decision maps record the kind of proof for each key. The journal summaries retain original run boundaries, including the resumed negative run. [Historical core fingerprints](records/historical-cores.json) identify the large original journals by digest and entry count. They are unnecessary for a fresh traversal.

The search code, square lists and computed certificates were extracted from the author's order-23 research files. The historical negative branch combined a stopped prefix and a completed continuation. The seed generator in this package enumerates all block connections modulo permutations of equal-sized blocks and does not use the earlier trace inequalities. Separate checks regenerated both seed catalogues and repeated all recorded exclusion decisions. Both fresh order-23 queues were run to exhaustion from the v0.1.0 checkout. The 6,456 ordinary and 5,266 marked candidates matched their archived Gram keys and exact scores. The [full replay record](records/full-replay.json) gives the final cursors, parallelism, elapsed times and canonical SHA-256 digests. Run the independent comparison with `python3 -B verify_complete.py work/ordinary work/negative` after the closure commands finish.

The mathematical coverage of the two branches, the ascent, the high-minor boundary and the edit inequalities are given in the accompanying article. The prior reduction to these two correlation patterns, including the elimination of +7, is documented in the [versioned companion supplement](https://github.com/kami9811/order23-determinant-reproduction/tree/v1.0.0). The present package contains author-generated code and records only. Springer template files and previously published sign-matrix tables are obtained from their respective sources.
