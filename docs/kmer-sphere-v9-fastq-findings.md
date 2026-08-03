# K-mer sphere v9 materialized FASTQ equivalence findings

## Conclusion

V9 passed every frozen implementation-equivalence gate. The project may
advance to a full-depth materialized FASTQ and fresh catalog-delta validation,
while keeping the v8b caller locked.

Nineteen libraries materialized about 190,000 uniform whole-genome read pairs
plus 136 targeted control pairs into paired gzip FASTQ files. For every library
and all 249 anchors, the manifest-side oracle and the independent FASTQ parser
returned identical phased-fragment counts. Pair counts and neighborhood calls
also agreed exactly. The run took 31.7 seconds with 0.31 GB peak RSS.

## Paired audit result

The same post-error read sequences were evaluated before writing and after
gzip FASTQ parsing. The FASTQ path validated R1/R2 names and lengths, applied
canonical 31-mer matching, combined marker islands within each pair, and used
the locked `sparse_o8_t8_c050` aggregation rule. It received no source genome,
coordinate, truth label or manifest fields.

All frozen gates passed:

- 19/19 libraries completed;
- parsed and manifest pair counts matched in 19/19;
- zero disagreements among 4,731 library-by-anchor counts;
- calls matched in 19/19;
- both eight-anchor broad-band controls called their intended neighborhood;
- four one- or two-anchor high-mass controls abstained; and
- every FASTQ/manifest checksum was recorded with peak RSS below 16 GB.

The boundary controls reproduced the intended geometry. Eight distinct
anchors with one phased fragment each produced occupancy 8, mass 8,
concentration 0.125 and a call. Twenty fragments at one anchor and 40 fragments
split across two anchors produced no call despite far greater local density.
Thus the actual read parser preserves the distinction between a broad sparse
branch band and a narrow dense hotspot.

## Biological-library diagnostics

At the deliberately reduced 10,000-pair scale, standard/high-error HDE04 and
HDE06 libraries produced their corresponding calls. Low and boundary-low
libraries generally abstained, and the two reduced dual libraries each called
only the better-sampled neighborhood. These are diagnostics, not failures:
V9 was preregistered as a pipeline-scale equivalence audit and does not retain
the 10x coverage of v8/v8b. Both analysis paths made the same decisions.

## Interpretation and next boundary

V9 closes the specific risk that v8b succeeded only because Poisson thinning
bypassed FASTQ parsing, read orientation or pair-phase implementation. Actual
gzip materialization, reverse-complemented R2 reads, substitutions, canonical
k-mers and pair-name validation reproduce the oracle exactly.

It does not validate empirical sequencing qualities, indels, laboratory bias,
full-depth throughput or unseen genomes. The next experiment should restore
10x full-depth FASTQ for a smaller locked sentinel panel and add genuinely new
catalog-delta genomes. It should keep implementation equivalence as a hard
gate while separately measuring biological sensitivity and open-world false
calls.

## Artifacts

- Preregistration: `docs/kmer-sphere-v9-fastq-preregistration.md`
- Frozen panel: `results/kmer_sphere_v9_fastq_panel.json`
- Audit result: `results/kmer_sphere_v9_fastq_audit.json`
- Figure: `results/kmer_sphere_v9_fastq_summary.png`
- Implementation: `kmer_sphere_v9_fastq_audit.py`
- Tests: `test_kmer_sphere_v9_fastq_audit.py`

Generated FASTQ and manifest files live under ignored `data/v9/`; their paths
and SHA-256 checksums are recorded in the result and they are deterministically
rebuildable from the frozen panel and source FASTA files.
