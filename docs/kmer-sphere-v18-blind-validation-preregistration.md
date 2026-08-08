# K-mer sphere V18 independent blind-validation preregistration

## Objective and frozen caller

V18 tests the unchanged V17 production contract under concealed truth.  The caller
is `sparse_o8_t8_c050`; no marker threshold, decision threshold or robustness
envelope may change.

The primary independent panel uses new genomes that were not biological evaluation
units in V14--V17.  A supplemental real-read panel tests sequencing-modality
transport using public isolate reads whose assembly identity was previously verified.

## Units and panel

The primary biological unit is the genome:

- eight previously unevaluated HDE04-neighborhood genomes;
- sixteen previously unevaluated nearest outside-neighborhood genomes.

Selection is deterministic from the frozen 292-genome catalog, stratifying HDE04 by
submitter and ordering negatives by minimum sketch distance.  Every blind genome has
new fold signatures that exclude that genome from marker training.

The supplemental units are public runs:

- Y7FG / `SRR9729124`, sequence-identity matched to `GCF_016803185.1`;
- Y7XP / `SRR9729120`, sequence-identity matched to `GCF_016803255.1`;
- Ind63-37 / `SRR22121293`, exact-BioSample outside-neighborhood negative.

These genomes were used previously, so they are modality controls rather than new
genome units.  Their insert distributions are unverified; results are reported
separately from the V17 envelope-confirmatory primary panel.

## Blind protocol

1. `prepare-panel` writes an opaque-ID panel, fold signatures and a SHA-256 truth
   commitment.  The plaintext truth mapping remains under ignored `data/v18/`.
2. `materialize-blind` uses the sealed mapping to generate anonymous FASTQs and a
   scan contract containing no expected labels or source accessions.
3. The scan contract is committed before `scan-blind`.
4. `scan-blind` reads only anonymous FASTQs, blind fold signatures and the frozen
   caller, then writes calls without truth attribution.
5. Blind calls are committed before `reveal`; reveal proceeds only if the plaintext
   truth SHA-256 matches the original commitment.

## Libraries

Each independent HDE04 genome contributes four PE150 synthetic libraries at 0.5x
against 9.5x outside-neighborhood background, with 0.2% substitutions and 350-bp
insert.  Each independent negative contributes two 10x PE150 libraries.

Each real positive run is deterministically subsampled to 0.5x equivalent coverage.
The real negative is subsampled to 10x.  Reads longer than 150 bp are right-trimmed
to 150; shorter reads are ineligible.  Real-read insert size remains unverified.

## Frozen gates

Primary genome success requires at least three of four positive libraries to call
HDE04; a negative genome fails if either library calls any label.

Blind validation passes only if:

1. all 8/8 independent positives succeed and the Wilson 95% lower bound is >=0.65;
2. all 16/16 independent negatives remain silent and the Wilson 95% specificity
   lower bound is >=0.80;
3. both real HDE06 controls call HDE06 and the real negative remains silent;
4. truth commitment, fold exclusion, FASTQ counts/hashes and blind-scan reconciliation
   all pass;
5. peak RSS remains below 16 GB.

The Wilson thresholds reflect the limited available independent genome counts and
must be reported, not described as production-grade precision.  Any failed gate
returns to a new development cycle; V17 cannot be modified after reveal.

