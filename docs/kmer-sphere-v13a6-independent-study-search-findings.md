# K-mer sphere V13a6 independent-study HDE06 search findings

Status: complete on 2026-08-05. No new independent-study HDE06 BioSample was
found. V13b remains blocked by the same two-study replication gate.

## Retrieval result

V13a6 closed the principal taxonomic and repository gaps left by V13a. The
search contract was frozen before querying taxonomic descendants, the current
and historical species names, NCBI SRA and the refreshed NCBI assembly report.

| Route | Server count | Retrieved | Interpretation |
|---|---:|---:|---|
| ENA `tax_tree(165179)` filtered runs | 168 | 168 | Nine more than the prior exact-taxid snapshot |
| ENA current name `Segatella copri` | 159 | 159 | Reproduces the original exact-name universe |
| ENA historical name `Prevotella copri` | 0 | 0 | ENA has normalized these records to the current name |
| NCBI SRA taxonomic subtree | 169 | 169 | One additional newly public run not yet mirrored to ENA |
| NCBI SRA current-name query | 169 | 169 | NCBI expands the organism taxonomy |
| NCBI SRA historical-name query | 169 | 169 | Historical name resolves to the same taxonomic subtree |
| NCBI assembly report | 1,156 | 1,156 | Complete refreshed assembly metadata snapshot |

The repository union contains 169 runs. Compared with the frozen 159-row V13a
snapshot, ten runs representing ten BioSamples and four studies were new.

## Identity screen

Every new run was screened with the frozen first 50,000 synchronized read pairs
against all 292 V7 genome sketches. No caller feature, V8 marker or band
diagnostic was used.

| Study | Runs / BioSamples | Submitted identity | Best HDE06 coverage range | HDE06 margin range | Result |
|---|---:|---|---:|---:|---|
| PRJDB10679 | 7 / 7 | DSM 18205 / JCM 13464 | 0.0354–0.0708 | −0.7173–−0.3333 | strict outside-both |
| PRJNA746600 | 1 / 1 | DSM 18205 | 0.0857 | −0.8508 | strict outside-both; linked assembly agrees |
| PRJNA231221 | 1 / 1 | FDAARGOS_1573 | 0.0874 | −0.8608 | strict outside-both; linked assembly agrees |
| PRJNA1427662 | 1 / 1 | 20HL / Pig_SRTC | 0.0813 | −0.5039 | strict outside-both |

The last unit, `SRR37351042 / SAMN55927481`, was the most important repository
edge case. It was released on 2026-02-24 and was present in NCBI SRA but absent
from ENA's FASTQ mirror. The anonymous 371,132,815-byte normalized SRA object
was downloaded and matched NCBI's MD5 exactly. Its 50,000 read pairs were
synchronized. The global best reference was outside-both An893 at coverage
0.5852, whereas the best HDE06 coverage was only 0.0813.

All ten candidates' global-best references classify as strict outside-both.
The frozen high-priority HDE06 rule required coverage at least 0.40, margin at
least 0.20 and an HDE06 global best; zero candidates met any combined gate.

## Conclusion and limits

The answer within the frozen public INSDC search space is negative: no other
eligible HDE06 BioSample from an independent study was found. This is stronger
than the earlier exact-taxid result because descendant taxids, historical names
and an NCBI-only run were explicitly reconciled and screened.

This remains a public-catalog statement, not proof that no HDE06 isolate exists.
An incorrectly deposited sample outside the species taxonomic subtree or a
private/unreleased dataset would not be captured. The minimum remaining need is
still one HDE06 BioSample from a study other than PRJNA217052. The defensible
next route is data-owner outreach or new isolate sequencing, not threshold
relaxation or counting more PRJNA217052 samples as independent replication.
