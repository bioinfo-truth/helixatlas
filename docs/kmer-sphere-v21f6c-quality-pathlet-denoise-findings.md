# V21f6c quality-aware pathlet denoise findings

Issue: [#96](https://github.com/bioinfo-truth/helixatlas/issues/96)

## Outcome

V21f6c passed its **revealed development mechanism test**. Quality-aware,
candidate-free overlap between distinct paired fragments recovered a positive
truth-versus-major soft margin in all four frozen V21f6b misses. All 48 matched
no-target, systematic-error, and chimera controls emitted zero factors.

This is not a prospective sensitivity or specificity estimate. It establishes
that denoise can be represented as a soft `PathLanguage` plugin without editing
reads, deleting paths, or declaring strain presence.

## Plugin semantics

The plugin treats the reads as immutable observations:

```text
independent paired fragments
          │
          ▼
seeded relative pathlet overlaps on the sphere
          │
          ▼
Phred-weighted shared-base likelihood + paired-insert start interval
          │
          ▼
{positioned pathlet alternatives | error/null explanation}
          │
          ▼
soft likelihood factor on PathLanguage
```

Each factor is therefore a constraint in the broad inference sense, but not a
hard membership filter. It has three effects:

- **annotation:** records the two source molecules, admissible start interval,
  event count, cycle concentration, and consensus digest;
- **weighting:** changes the relative log weight of compatible paths;
- **no hard exclusion:** leaves the path-language membership hash unchanged.

Mutually exclusive relative offsets remain explicit alternatives within one
factor. If the number of offsets, alternatives, factors, or candidate states
exceeds its fixed bound, discovery abstains with `resource_bound_exceeded`; it
does not keep only the highest-ranked histories.

## Results

| frozen V21f6b miss | factors | alternatives | candidate states | truth − major log weight |
| --- | ---: | ---: | ---: | ---: |
| `GCF_025151535.1_v21f6b_1`, seed 0501 | 1 | 1 | 499 | 222.38 |
| `GCF_024330845.1_v21f6b_1`, seed 0502 | 1 | 8 | 856 | 176.03 |
| `GCF_025151535.1_v21f6b_2`, seed 0501 | 1 | 5 | 555 | 213.43 |
| `GCF_025151535.1_v21f6b_1`, seed 0502 | 1 | 4 | 520 | 169.64 |

The minimum target margin was 169.64 log-weight units. The magnitude is useful
for checking direction and mechanism inside this fixed implementation; it is
not calibrated as a posterior probability or a cross-experiment presence
threshold.

| matched control | cells | cells with factors | hard constraints | unique identities |
| --- | ---: | ---: | ---: | ---: |
| no-target | 16 | 0 | 0 | 0 |
| systematic cycle error | 16 | 0 | 0 | 0 |
| chimera | 16 | 0 | 0 | 0 |
| **total** | **48** | **0** | **0** | **0** |

All emitted target plugins changed the soft state but not language membership.
Reversing input order reproduced the same factors and audit, plugin replay was
idempotent, no resource bound was reached, and no reference candidate sequence
was used. Peak RSS was 0.298 GiB. Frozen V21f6b artifacts retained their hashes,
and V21g remained sealed.

Pairwise overlaps that share a molecule are merged into one connected evidence
factor before scoring. This prevents a three-fragment triangle (`AB`, `AC`,
`BC`) from counting the same read two times. The connected factor keeps all
position/offset proposals as alternatives; combining them into a joint consensus
is intentionally left to the next inference layer.

## What changed relative to exact 21-mer replication

The four V21f6b misses did not contain an exact non-major 21-mer at the same
major-path coordinate in two fragments. They nevertheless contained independent
fragment reads that overlapped strongly in a **latent relative coordinate**.
One audited example had a 41 bp overlap with 97.56% read-to-read identity,
18 supported differences from the best major window, and no differences from
the simulated alternate path.

V21f6c first aligns those fragment observations to each other, then uses mate
placement and the insert distribution to restrict where the shared pathlet can
lie. This reverses the overly strict V21f6b order, which first demanded an exact
major-coordinate k-mer match.

## Interpretation

The result supports the plugin view discussed for denoise:

1. A probable sequencing error remains available through the factor's null
   explanation; the read is not rewritten.
2. Repeated, high-quality, geometry-compatible disagreement raises the weight of
   the corresponding local path equivalence classes.
3. Hardening is a separate policy decision. V21f6c neither removes alternatives
   nor promotes its soft evidence to a biological presence call.

The clean 4/4 versus 0/48 separation is encouraging because it closes the exact
replication failure mechanism on this frozen development set. It does not yet
show generalization: the targets were selected after the V21f6b result was
revealed, and the simulations contain only substitutions in equal-length paths.

## Next boundary

The next implementation step should combine all soft factors with the other
plugins in a joint path-equivalence inference rather than score only a supplied
sequence. The solver should return the smallest remaining path class or mixture
that explains the factors, preserve start/offset alternatives, and expose an
explicit residual/null mass. Only after that interface is fixed should a new
seed/genome prospective experiment test whether soft evidence can safely be
hardened or used by the presence caller.

Reproduce the development experiment with:

```bash
uv run python kmer_sphere_v21f6c_quality_pathlet_denoise.py
uv run python -m unittest tests.test_path_language tests.test_pathlet_denoise
```

Machine-readable result:

- `results/kmer_sphere_v21f6c_quality_pathlet_denoise.json`
