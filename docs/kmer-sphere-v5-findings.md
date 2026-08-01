# K-mer sphere v5 candidate-path findings

## Executive conclusion

V5 did **not** pass its preregistered held-out gates, so the biological panel
was not expanded.

The selected `P` module confirms one important part of the candidate-path
hypothesis: multi-event fragment phase is real information. Independently
permuting event support among fragments, while preserving every event's local
count and branch density, reduced both frontends to zero path signatures and
zero sample calls. A locally phased branch therefore contains more evidence
than an unlinked cloud of k-mers.

That evidence is not sufficient to identify a strain. On five independent
held-out standard major-only libraries, `P` called 5/5 with both frontends.
Median false path rates were 5.44/Mb externally and 4.98/Mb reference-free,
versus the frozen maximum of 0.50/Mb. The external frontend also called the
synthetic paralog, the reference-free frontend called the clustered-error
control, and both called the heterogeneous-abundance control rather than
abstaining.

Positive sample calls were also not reliable evidence of target recovery.
All stress-positive libraries were called, but `P` retained only 4/26
coordinate-recoverable truth paths externally and 6/26 reference-free. The
calls were therefore driven mainly by non-target paths. V5 separates two
claims that should no longer be conflated:

1. fragment phase can establish the presence of a local alternate haplotype;
2. the identity of that haplotype as a particular strain requires additional,
   independently identifiable branch context.

## Frozen design

The [preregistration](kmer-sphere-v5-preregistration.md) froze 12 development
and 12 held-out 2 kb truth windows after excluding every v1--v4 window by
10 kb in both genomes. A pre-panel feasibility audit found no eligible
low-divergence windows, so the allocation was amended before any v5 candidate
annotation to six medium- and six high-divergence windows per split. The
12+12 total, exclusion boundary, thresholds, and data split were unchanged.

Complete paired-end whole-genome libraries were the independent units.
External-pangenome and reference-free frontends received the same seeded
library and formed paired blocks. Development used three libraries per core
condition; held-out confirmation used five fresh libraries per condition.

| Condition | HDE06 | HDE04 | Error | Held-out libraries/frontend |
|---|---:|---:|---:|---:|
| Standard negative | 20x | 0x | 0.2% | 5 |
| Standard positive | 15x | 5x | 0.2% | 5 |
| Stress negative | 100x | 0x | 1.0% | 5 |
| Stress positive | 95x | 5x | 1.0% | 5 |

V5 evaluated the full 2^4 factorial of multi-site fragment phase (`P`),
complete-path localization (`G`), path-versus-error likelihood (`L`), and
local branch-mass conservation (`B`). Every configuration also used the
mandatory three-locus shared-abundance model. Algorithm-facing read names were
opaque; HDE04 sequence and truth fields were evaluation-only.

## Development selection

Development locked `P` before held-out execution. It was the feasible
configuration with the lowest worst negative/control path rate; `PL` produced
the same evidence table and lost the final tie on parsimony. Selection was a
ranking among feasible configurations, not a claim that development
specificity was acceptable.

| Configuration | Max negative paths/Mb | Negative calls | Pooled truth retention | Feasible |
|---|---:|---:|---:|---|
| Baseline | 786.89 | 18 | 0.964 | yes |
| L | 620.72 | 16 | 0.696 | yes |
| P | 8.19 | 9 | 0.625 | yes |
| PG | 5.73 | 4 | 0.527 | no |
| PGLB | 0.95 | 0 | 0.098 | no |

The factorial exposes a specificity--retention frontier rather than a
separating rule. `P` greatly reduced random high-error paths. Adding `G`
removed more negative calls but lost too much standard-positive truth.
`B` was more severe: configurations containing it could approach the desired
false-path rate only by discarding most recoverable truth paths. `L` was
effectively redundant once `P` required several jointly supported events.

Development already warned that the selected rule was imperfect: `P` made
nine negative/control sample calls and called both heterogeneous-abundance
controls. The preregistered advance rule nevertheless permitted held-out
execution because feasibility was defined by coordinate power, standard truth
retention, and standard-positive calls before the lexicographic specificity
ranking.

## Held-out core results

| Condition | Frontend | P calls | Median paths/Mb (range) | Truth retention | Median shared fraction |
|---|---|---:|---:|---:|---:|
| 20x/0x, 0.2% | External | 5/5 | 5.44 (4.97--6.16) | n/a | 0.276 |
| 20x/0x, 0.2% | Reference-free | 5/5 | 4.98 (4.14--5.82) | n/a | 0.259 |
| 15x/5x, 0.2% | External | 5/5 | 47.85 (46.48--49.74) | 54/57 (0.947) | 0.297 |
| 15x/5x, 0.2% | Reference-free | 5/5 | 470.36 (467.00--480.35) | 39/57 (0.684) | 0.286 |
| 100x/0x, 1% | External | 0/5 | 0.24 (0.00--0.47) | n/a | n/a |
| 100x/0x, 1% | Reference-free | 3/5 | 5.31 (2.04--6.54) | n/a | 0.285 |
| 95x/5x, 1% | External | 5/5 | 18.44 (17.47--22.81) | 4/26 (0.154) | 0.096 |
| 95x/5x, 1% | Reference-free | 5/5 | 85.23 (83.25--87.34) | 6/26 (0.231) | 0.131 |

The standard negative and positive libraries produced strikingly similar
shared fractions despite different biology. Standard negatives had apparent
fractions of 0.259--0.276, while the true 25% standard mixtures were estimated
at 0.286--0.297. The mandatory abundance fit can therefore select a coherent
subset of repeat/copy paths in a pure sample. Cross-locus agreement is useful
for measurement only after path identity has been established.

The stress condition makes the same point from the sensitivity side. The
external frontend successfully rejected all five random-error negatives, but
only four recoverable target paths survived across five stress-positive
libraries. Nevertheless all five samples were called because unrelated
background paths formed an apparently coherent set. The reference-free
frontend retained six target paths, called three of five stress negatives,
and estimated the 5% mixture at a median 13.1%.

## Mechanism controls

| Control | External call | Reference-free call | Interpretation |
|---|---:|---:|---|
| Synthetic paralog | 1/1 | 0/1 | P cannot by itself distinguish a copied path from a strain path |
| Clustered error | 0/1 | 1/1 | Reference-free graph admits recurrent multi-event error paths |
| Phase permuted | 0/1 | 0/1 | Joint fragment phase is necessary and is not reproduced by marginal density |
| Heterogeneous abundance | 1/1 | 1/1 | A global robust subset can hide incompatible local abundances |

The phase permutation is the cleanest positive mechanistic result from v5.
It preserves local marker counts but destroys which opaque fragments jointly
support separated events. Both frontends then produced zero retained path
signatures. The failure is therefore not that phase is meaningless; it is that
real biological repeats, copied sequence, and structured error can also carry
phase.

## Frozen gate decision

Passed:

- coordinate-ceiling power: 0.95, threshold 0.75;
- external standard-positive retention: 0.947, threshold 0.90;
- standard- and stress-positive sample-call gates for both frontends;
- pooled positive fraction-error and abundance-CV gates for both frontends;
- phase-permuted controls and external clustered-error control;
- peak RSS: 6.16 GB across the complete run, below 16 GB.

Failed:

- both frontends called 5/5 standard-negative libraries;
- reference-free standard-positive retention was 0.684, below 0.80;
- reference-free called 3/5 stress-negative libraries;
- external called the synthetic paralog and reference-free called the
  clustered-error control;
- maximum negative/control rates were 6.16 and 6.95/Mb, versus 0.50/Mb;
- neither heterogeneous-abundance control abstained.

Consequently `all_pass=false` and `expand_panel=false`. The pooled fraction
error gates passing does not rescue the model: stress-positive fractions were
biased, and sample identity had already failed specificity and truth-retention
gates.

## Interpretation and next experiment

V5 supports a two-level vocabulary for future work:

- **local alternate-path presence**: multiple fragments phase separated edits
  on one local path;
- **strain identity**: a set of such paths is uniquely compatible with one
  strain or one phylogenetic edge after copy, repeat, and open-set alternatives
  are considered.

Short paired reads can support the first claim. They cannot connect arbitrary
non-overlapping loci by physical phase, and shared abundance did not supply
that missing identity. A reference-free caller should therefore report an
unidentified alternate haplotype unless it obtains additional identity
information; it should not promote any coherent local branch set to a named
strain.

The next key validation should test an **identity-anchored branch set** rather
than another local threshold sweep:

1. build a comparative panel of unique, copy-aware local paths assigned to
   specific phylogenetic edges among several close strains;
2. score each locus against the major path, every compatible strain-edge path,
   and explicit repeat/paralog/error/open-set nulls;
3. combine only independently unique loci that vote for the same edge; shared
   reads remain unassigned and abundance is estimated only after identity;
4. compare ordinary short paired reads with linked or long molecules to test
   whether physical cross-locus phase resolves cases that short reads cannot;
5. freeze new close-strain mixtures, pure-strain repeats, copy-number changes,
   clustered errors, and unknown-strain controls before confirmation.

The primary endpoint should be edge-identity likelihood and open-set
abstention at the whole-library level. Local path retention remains a required
safeguard, but no longer serves as the identity endpoint itself.

## Reproducible artifacts

- Preregistration: `docs/kmer-sphere-v5-preregistration.md`
- Frozen panel: `results/kmer_sphere_v5_panel.json`
- Development: `results/kmer_sphere_v5_development.json` and
  `results/kmer_sphere_v5_development_candidates.json.gz`
- Held-out: `results/kmer_sphere_v5_heldout.json` and
  `results/kmer_sphere_v5_heldout_candidates.json.gz`
- Summary and figure: `results/kmer_sphere_v5_summary.json`, `.png`, `.pdf`
- Panel SHA256: `d3cde1e1a941e87afb5ac954c49e0c25e913ba78fed11fb4548dfde6b7812f29`
- Development candidate SHA256:
  `bd42ef1d9e5620bb081c863c724ccba903d085ceb327399df3da48032c59e469`
- Held-out candidate SHA256:
  `5448e66e5e540c5d56d2e26669b189fd4c7c99739f7d605705dc331fd7a6c4f1`
- Code: `kmer_sphere_v5_validation.py`,
  `branch_path_identifiability.py`, `summarize_kmer_sphere_v5.py`
- Tests: `test_kmer_sphere_v5.py`,
  `test_branch_path_identifiability.py`,
  `test_summarize_kmer_sphere_v5.py`
