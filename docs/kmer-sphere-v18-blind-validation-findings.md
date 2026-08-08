# K-mer sphere V18 blind-validation findings

## Executive conclusion

V18 passed every concealed-truth gate without changing the V17 caller or operating
envelope.  After blind calls were committed, reveal showed:

- 8/8 new independent HDE04 genomes succeeded;
- 16/16 new independent outside-neighborhood genomes remained silent;
- both public real-read HDE06 controls called HDE06;
- the public real-read outside-neighborhood control remained silent.

The frozen `sparse_o8_t8_c050` caller may advance to productionization within the
V17-supported envelope.  This is not evidence for operation outside PE150, >=0.5x,
<=2% substitutions and insert 250--500 bp.

![V18 summary](../results/kmer_sphere_v18_blind_validation_summary.png)

## Blind chronology

The [preregistration](kmer-sphere-v18-blind-validation-preregistration.md) defined
the panel and gates before outcomes.  The audit trail has four immutable stages:

1. commit `415610c` recorded 27 opaque units, blind fold signatures and the SHA-256
   truth commitment while plaintext truth remained under ignored `data/v18/`;
2. commit `e4ba125` recorded a truth-free contract for 67 anonymous FASTQ libraries;
3. commit `e034810` recorded all blind calls before reveal;
4. reveal verified the original truth SHA and joined calls to the sealed mapping.

The scan contract contains no `truth_label` or source `accession` fields.  All
7,887,540 parsed read pairs matched the committed totals.

## Independent genome panel

The primary panel contained eight HDE04 genomes and sixteen closest
outside-neighborhood genomes not previously used as biological evaluation units in
V14--V17.  Each new blind fold excluded its test genome from marker training.

Positive genome success required at least three of four 0.5x libraries.  All 8/8
passed, giving a Wilson 95% interval of 0.676--1.000.  A negative genome failed if
either 10x library called any label; all 16/16 passed, giving a specificity Wilson
interval of 0.806--1.000.

The perfect point estimates satisfy the preregistered thresholds, but the lower
bounds remain modest because only eight positive and sixteen negative independent
genomes were available.  The result supports a controlled release with monitoring,
not a claim of precisely known clinical-grade error rates.

## Public real-read controls

Three public isolate datasets had previously passed independent assembly-identity
adjudication:

- Y7FG / `SRR9729124`: HDE06 called;
- Y7XP / `SRR9729120`: HDE06 called;
- Ind63-37 / `SRR22121293`: no HDE04/HDE06 call.

These reads transported the caller across real sequencing errors and FASTQ content.
However, Y7FG/Y7XP were previously evaluated genomes, the negative is one unit, and
insert-size distributions were not independently verified.  They are therefore
supporting modality controls rather than independent HDE06 genome validation.

## Frozen gate result

| Gate | Result | Threshold |
|---|---:|---:|
| independent positive genomes | 8/8 | 8/8 |
| positive Wilson lower bound | 0.676 | >=0.65 |
| independent negative genomes | 16/16 | 16/16 |
| specificity Wilson lower bound | 0.806 | >=0.80 |
| real HDE06 controls | 2/2 | 2/2 |
| real negative false calls | 0 | 0 |
| FASTQ pair mismatches | 0 | 0 |
| peak RSS | 0.505 GB | <16 GB |

All gates passed and no marker, threshold or V17 envelope field changed.

## Productionization boundary

V19 may package the validated caller, but must preserve:

- the exact caller/versioned marker database;
- the V17 envelope and `abstain_unsupported` action;
- evidence and QC output rather than bare positive/negative labels;
- the limitations around independent HDE06 coverage and Wilson precision;
- drift monitoring and rollback because the blind panel is finite.

## Artifacts

- Preregistration: `docs/kmer-sphere-v18-blind-validation-preregistration.md`
- Blind panel: `results/kmer_sphere_v18_blind_panel.json`
- Truth commitment: `results/kmer_sphere_v18_truth_commitment.json`
- Blind signatures: `results/kmer_sphere_v18_blind_signatures.json.gz`
- Truth-free scan contract: `results/kmer_sphere_v18_blind_scan_contract.json`
- Pre-reveal calls: `results/kmer_sphere_v18_blind_calls.json`
- Revealed truth: `results/kmer_sphere_v18_revealed_truth.json`
- Final result: `results/kmer_sphere_v18_blind_validation.json`
- Figure: `results/kmer_sphere_v18_blind_validation_summary.png`

