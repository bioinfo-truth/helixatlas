# V22 redundancy-tolerant PathLanguage — terminology amendment

Amends: `v22-redundancy-tolerant-path-language-preregistration.md` (frozen;
left unchanged — this document is the authoritative mapping).

## What is amended

The frozen prereg uses the word "oriented" in five places. That word is now
read as **forward-literal** per the owner-confirmed glossary alignment. No
gate, panel, threshold, seed, event position, or outcome is changed; this is a
terminology clarification, not a re-run.

## Frozen architectural fact

There is **one forward-literal PathLanguage**. Both read ends are
forward-canonicalized (`read 正向化`): R2 is stored reverse-complemented and
reverse-complemented again before walking/indexing, so R1 and R2 both fall on
the template forward strand. `K` and `RC(K)` are distinct literal strings and
are therefore distinct keys; they are never merged (no RC canonicalization).
Direct repeats (same literal) collapse; inverted repeats (`K` vs `RC(K)`)
do not. On a single-strand assembly `RC(K)` is normally absent unless the
reverse-complement literal itself occurs on the forward strand.

## Phrase-by-phrase mapping

| prereg phrase | forward-literal reading |
| --- | --- |
| §1 "an oriented occurrence index" | a forward-literal occurrence index |
| §3 "oriented k-mer space (both `K` and `RC(K)` are indexed)" | forward-literal k-mer keys; `RC(K)` is a distinct literal key, present only where that literal occurs on the forward strand |
| G1 "oriented index correctness … both `K` and `RC(K)` recorded" | forward-literal index correctness: keys are forward literals; `RC(K)` is a distinct key, not a second strand |
| G6 "oriented-unique … μ=1 in both strands" | forward-unique: μ=1 as a forward literal (both read ends forward-canonicalized); the `RC` literal is irrelevant to a forward-walked read |
| §7 "max multiplicity per locus (from the oriented occurrence index)" | max multiplicity = max forward-literal occurrence count within the PathLanguage (reads forward-canonicalized) |

## Where the operative results already reflect this

- G6 was verified in Phase 1 as **forward μ=1** for all six carriers
  (`results/kmer_sphere_v22_phase1.json`); the earlier `RC(kmer)==1` check was
  a misreading and was removed.
- The occurrence index, divergence disambiguation, and sphere-flow runners all
  key on forward literals.

## Source of truth

`docs/wiki/glossary.md` — updated entries `sphere node`, `occurrence index`,
`max multiplicity`, and the new `read 正向化（read forward-canonicalization）`.
