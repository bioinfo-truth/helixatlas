# K-mer sphere v9 materialized FASTQ equivalence preregistration

Status: frozen on 2026-08-02 before any v9 fragment manifest or FASTQ was
generated.

## Question

V9 asks whether an actual gzip FASTQ reader and paired-read signature caller
reproduce the evidence obtained from the exact same frozen fragment manifest.
It is an implementation-equivalence audit, not a new sensitivity estimate.
Neighborhood definitions, 249 anchors, 10,553 signature markers and the v8b
`sparse_o8_t8_c050` rule cannot change.

## Paired design

Each complete library is one independent audit unit. A seeded manifest selects
source accession, contig, fragment start, substitutions and synthetic control
records. The materializer derives paired 150 bp reads at a 350 bp insert and
writes R1/R2 gzip FASTQ. Before writing, the oracle counts exact multi-island
anchor phase from those same read sequences. The blinded FASTQ path then
parses, validates pair names and counts evidence independently. Anchor counts,
not individual reads, are the paired response.

The frozen panel contains 19 libraries with 10,000 uniform whole-genome pairs
each before targeted control inserts: HDE04 and HDE06 standard, low and
high-error members; boundary-member low libraries; two dual positives;
background and nearest-outside negatives; and, for each label, an eight-anchor
broad-band positive, one-anchor high-mass negative and two-anchor high-mass
negative. The reduced pair count limits disk cost and does not preserve v8's
10x sensitivity interpretation.

## Frozen implementation

- canonical 31-mers are matched only to the frozen signature index;
- a pair supports an anchor once when its two reads jointly contain markers
  from at least two islands;
- substitutions are applied before oracle counting and FASTQ writing;
- R2 is reverse-complemented from the opposite fragment end;
- the FASTQ caller receives no accession, truth, coordinate or manifest data;
- calls use at least eight occupied anchors, eight phased fragments total and
  at most 50% of mass at one anchor.

## Frozen gates

1. every manifest record has exactly one R1/R2 pair with matching names;
2. parsed pair counts equal manifest pair counts in all 19 libraries;
3. every one of 249 anchor counts is identical between oracle and FASTQ paths;
4. all library calls are identical between paths;
5. both eight-anchor broad-band controls call their intended label;
6. all one- and two-anchor high-mass controls abstain;
7. all libraries complete, gzip files have recorded checksums and peak RSS is
   below 16 GB.

Only a complete pass authorizes expansion to full-depth materialized FASTQ
and new biological/catalog-delta validation. A failure is an implementation
bug to localize in materialization, strand handling, canonicalization,
pairing, gzip parsing or error injection; aggregation thresholds cannot be
changed in V9.

## Limitations

This audit uses simulated substitutions, fixed read/insert lengths and a small
pipeline-scale subset of already known genomes. It does not model indels,
quality-dependent base calling, real laboratory bias, abundance calibration or
open-world strain identity.
