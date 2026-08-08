# K-mer sphere V13a5 adaptive de novo HDE06 recovery

Status: frozen on 2026-08-04 before downloading full FASTQs or assembling any
V13a4 screen-ranked run.

## Scope and status

V13a5 is an explicitly adaptive, exploratory data-recovery stage. V13a4 found
no run above its preregistered 0.50 sketch-coverage screen gate, but twelve runs
from PRJNA217052 had an HDE06 genome as global best with margins above 0.287.
V13a5 tests whether the three highest-coverage runs can be converted into
exact-run-BioSample draft assemblies that fall inside the frozen HDE06 edge.

Because selection used V13a4 outcomes and all units come from one study, V13a5
cannot validate caller performance or satisfy the two-study gate by itself.

## Frozen units

Select the three runs with the greatest V13a4 best-HDE06 sketch coverage among
runs whose global best reference is HDE06, breaking ties by larger HDE06 margin
and run accession:

- SRR26987571 / F2-A12;
- SRR26987561 / F2-B5; and
- SRR26987551 / F2-H5.

All are distinct BioSamples in PRJNA217052. Download both complete ENA FASTQs,
requiring exact byte count and MD5, gzip validity, synchronized pair identifiers
and ENA read-pair count.

## Frozen assembly and classification

Assemble each unit independently with SPAdes isolate mode and no reference:
`--isolate --only-assembler -k 21,33,55,77`. Retain scaffolds of at least 500
bases. An assembly is technically usable if total retained length is 3--5 Mb,
it has at most 500 retained scaffolds and N50 is at least 20 kb.

Identity is classified only by the frozen V7 canonical 21-mer bottom sketch:

- distance to HDE06 target at most `0.57763671875`;
- distance to HDE04 target at least `0.825927734375`.

V8 markers, the sparse caller and branch-band diagnostics are prohibited from
assembly selection or classification.

## Decision

If all three assemblies pass integrity, assembly-quality and HDE06-edge gates,
V13a5 recovers three new HDE06 biological units from one study. V13b remains
blocked until at least one additional eligible HDE06 unit from an independent
study is obtained, after which the total would be at least four units across
two studies. If any selected unit fails, no replacement is chosen post hoc.

No terminal-strain or open-world claim is permitted.
