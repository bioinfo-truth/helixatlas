# V21f4q preregistration: fresh-genome and fresh-locus validation

Issue: https://github.com/bioinfo-truth/helixatlas/issues/58

## Question and boundary

V21f4q asks whether the frozen V21f4o presence decision and V21f4p
block-aware identity set generalize beyond every genome and locus used to design
them.  It is an intermediate prospective validation before the one-time V21g
reserved-heldout qualification.  The six V21b reserved-heldout accessions remain
sealed.

No V21f4o/V21f4p parameter, threshold, class rule, or proposal setting may change
after this contract is frozen.  A failed gate is retained as the result; these
validation outcomes cannot become a tuning set and then be presented again as
prospective evidence.

## Experimental units and panel

Four locally materialized public *Segatella copri* assemblies that occur in
neither the V21b panel nor the V21f4n--p evaluation are selected before caller
execution.  Two 600 bp loci are chosen per genome by a checksum-seeded scan.
Each locus has unique 20-mer entrance and exit nodes and a primitive 6- or 10-base
motif.  The genome-by-locus combination is the independent validation unit;
factor cells and two simulation seeds are nested technical measurements.

The selected accessions, exact FASTA hashes, locus coordinates, sequence hashes,
cell schedule, and randomized execution order are stored in the frozen contract.
No caller outcome is generated until that contract is committed and pushed.

## Conditions and controls

Each of the eight loci contributes:

- twelve positive cells: six fixed combinations spanning 3/5/8 repeat copies,
  perfect/interrupted topology, 0.5x/2x alternate depth, 220/420 bp fragments,
  and constant/cycle quality, each with two seeds;
- four matched no-target cells spanning both fragment lengths and quality modes;
- two high-quality systematic-cycle-error controls, in which three adjacent read
  cycles are coherently miscoded in a seeded subset of otherwise major-strain
  fragments while genomic start positions remain heterogeneous;
- two heterogeneous chimera controls, in which independently chosen read pieces
  and mate links are recombined without inserting a shared biological path.

The controls deliberately distinguish repeated instrument-coordinate artifacts
and heterogeneous chimeras from a replicated genome-coordinate path.  A truly
recurrent identical chimera would be observationally equivalent to a real minor
path and is outside this short-read-only claim.

## Frozen caller and leakage controls

The candidate frontier remains the observed k-mer sphere corridor with no
reference candidate strings.  V21f4o scores physical-fragment path blocks using
the exact-duplicate-collapsed molecule lower bound.  V21f4p ranks the existing
denoised classes by maximum member block evidence and retains classes within the
fixed 0.05 likelihood-ratio floor.  Truth sequence, source label, fragment start,
realized insert, observability, reference candidates, and control type are not
caller inputs.

Truth-edge observability is computed after simulation and is used only for
evaluation stratification.  The simulator and run order are deterministic and
checksum locked.  The same frozen caller is applied to all sample types.

## Endpoints

Primary algorithmic endpoints are calculated over completely observable positive
cells and macro-averaged across genome-locus units:

1. V21f4o H1 presence sensitivity;
2. truth retained in the V21f4p top evidence set;
3. exact truth selected as the deterministic representative.

Specificity is the H1 rate in matched no-target cells.  Systematic-error and
chimera controls have a separate false-unique endpoint: an H1 followed by a
`resolved` one-member identity set.

Secondary endpoints are natural-sampling results, per-genome and per-context
results, top-set member width, resolved versus multi-explanation output, empty
frontiers, single-coherent-fragment versus independently replicated block
evidence, runtime per cell, peak RSS, determinism, and reference-candidate count.
Technical rows are never treated as biological replicates or used for binomial
confidence claims.

## Promotion gates

All gates are conjunctive:

- at least six of eight genome-locus units contain a completely observable cell;
- complete-observable unit-macro H1 sensitivity is at least 0.80;
- complete-observable unit-macro truth-in-top-set recovery is at least 0.90;
- complete-observable unit-macro exact-representative recovery is at least 0.80;
- every genome has non-zero complete-observable exact recovery;
- matched no-target H1 rate is at most 0.02;
- zero false-unique systematic-error controls and zero false-unique chimera
  controls;
- median top-set member width among complete-observable H1 cells is at most six;
- zero reference candidates, deterministic materialization/calls, and peak RSS
  below 2 GiB.

A pass closes the V21f4 development-remediation boundary and authorizes designing
V21g.  It does not itself open the V21b reserved heldout, qualify production, or
unblock V22.  A failure leaves V21g blocked and is reported without threshold
repair on these cells.
