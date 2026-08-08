# K-mer sphere V13a3 exhaustive assembly-alias recovery preregistration

Status: frozen on 2026-08-04 before matching previously unresolved run strains
to the complete V13a2 NCBI assembly snapshot.

## Purpose

V13a2 resolved the independent-background gap but found no new HDE06 unit by
exact run/assembly BioSample. V13a3 asks whether any of the remaining public
paired Illumina WGS runs can be linked provisionally to an independently
classified HDE06 assembly through a unique exact strain or isolate value.

## Frozen universe and matching rule

The run universe is every V13a ENA run that lacked an exact 3--5 Mb assembly
BioSample link in V13a2 and is not a V12b unit. The assembly universe is every
3--5 Mb record in the count-reconciled 1,156-record NCBI Datasets snapshot.
GenBank/RefSeq paired accessions are collapsed to one assembly identity.

Only ENA `strain` and `isolate` fields may be used. Unicode NFKC, case folding
and removal of non-alphanumeric characters are the only normalization. The
normalized value must be non-empty and map to exactly one canonical assembly
identity across the full assembly universe. Sample aliases, titles, substring
matches, submitter names and free text are prohibited.

## Independent classification and status

Matched assemblies are classified with the unchanged V13a2 frozen V7 21-mer
sketch boundaries. An HDE06-classified strain match remains a *provisional
alias*; it does not count as a biological unit and cannot authorize V13b.

If at least one new HDE06 provisional alias is found, V13a3 may authorize a
separately frozen, full-file identity audit. That audit must verify ENA byte and
MD5 values, paired identifiers and counts, at least 49,000 deterministic sampled
pairs, at least 0.80 canonical 21-mer containment in the declared assembly, at
least 0.02 margin over every alternative frozen HDE06 assembly, and support in
at least 95 of 100 assembly bins.

If fewer than three independently adjudicable aliases or fewer than two studies
are available, V13b remains blocked even if every available alias passes.

## Stopping rule

If no new HDE06-classified unique alias exists, no bulk FASTQ is downloaded.
The remaining action is prospective acquisition of three new HDE06 isolates
across at least two independent studies/batches. Direct caller-based screening
cannot be used to manufacture labels because that would make the identity
oracle circular.
