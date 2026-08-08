# K-mer sphere V17 robustness-envelope findings

## Executive conclusion

V17 confirmed a frozen operating envelope for the retained production
`sparse_o8_t8_c050` caller.  Development selected the broadest eligible candidate,
and the one-time heldout run passed every gate without narrowing or retuning:

- paired PE150 reads;
- target depth at least 0.5x;
- substitution error at most 2%;
- insert size 250, 350 or 500 bp;
- outside-neighborhood or 10x opposite-neighborhood background;
- action outside this envelope: `abstain_unsupported`.

The caller itself did not change.  V17 authorizes advancement to independent blind
validation, not direct production release.

![V17 summary](../results/kmer_sphere_v17_robustness_summary.png)

## Frozen two-stage design

The [preregistration](kmer-sphere-v17-robustness-envelope-preregistration.md)
defined 20 biological genomes, 7,488 technical libraries and 18 candidate
rectangular envelopes before simulation.  The full grid crossed four depths, three
error rates, three insert sizes, two contexts and eight Poisson seeds.  Strict
negatives were evaluated at 10x for each error/insert combination.

Development and heldout were split by genome.  A positive genome/factor cell had to
call at least 6/8 seeds.  Every cell included by a candidate had to succeed and all
included strict-negative libraries had to remain silent.  The eligible candidate
covering the most grid cells was selected.

## Development selection

Development contained four positive and four strict-negative genomes.  The selected
`d0.5_e0.02_i250_500` envelope covered 36 technical factor combinations per genome:

- 144/144 positive genome cells passed;
- 288/288 strict-negative libraries were silent;
- the selected minimum depth was 0.5x;
- maximum substitution error was 2%;
- all three insert sizes and both contexts were retained.

The development outcome and selection hashes were committed before heldout
simulation.

## Heldout confirmation

Heldout contained eight positive genomes (six HDE04 and two HDE06) and four strict
negatives.  Inside the locked envelope:

- 288/288 positive genome cells passed the 6/8-seed requirement;
- 288 strict-negative libraries made zero HDE04/HDE06 calls;
- all 20 fold exclusions remained intact;
- peak RSS was 0.645 GB against the 16 GB ceiling.

All heldout gates passed, confirming the development-selected envelope without
modification.

## Boundary behavior

The full stress grid makes the lower-depth boundary clear:

| Depth | Minimum heldout genome success across error/insert cells | Maximum |
|---:|---:|---:|
| 0.1x | 0% | 0% |
| 0.25x | 62.5% | 100% |
| 0.5x | 100% | 100% |
| 1.0x | 100% | 100% |

At 0.25x, standard-error/350-bp conditions happened to reach 100%, but robustness
did not transport across the complete error/insert grid.  Treating 0.25x as generally
supported would therefore overstate the evidence.  The production contract correctly
places its minimum at 0.5x.

Read length was not varied: only paired PE150 is supported.  The 250--500 bp insert
statement must not be generalized to different read lengths.

## Production-facing contract

```text
caller: sparse_o8_t8_c050
read layout: paired PE150
minimum target depth: 0.5x
maximum substitution error: 2%
supported insert sizes: 250, 350, 500 bp
supported backgrounds: outside-neighborhood, opposite-neighborhood 10x
outside envelope: abstain_unsupported
```

This is an evidence envelope rather than a promise that arbitrary real laboratories
have exactly known target depth or substitution error.  A production wrapper must
estimate observable proxies, flag unsupported inputs and avoid converting uncertainty
into a negative strain call.

## Next stage

V18 should evaluate this exact contract on an independent concealed-truth panel.
No marker, threshold or envelope change is permitted.  The blind panel should include
real public reads where possible, new synthetic mixtures with concealed truth, and
near-neighbor negatives.  Any failure returns to a new development cycle rather than
modifying V17.

## Artifacts

- Preregistration: `docs/kmer-sphere-v17-robustness-envelope-preregistration.md`
- Contract: `results/kmer_sphere_v17_robustness_contract.json`
- Development: `results/kmer_sphere_v17_robustness_development.json.gz`
- Selection: `results/kmer_sphere_v17_envelope_selection.json`
- Heldout result: `results/kmer_sphere_v17_robustness_validation.json.gz`
- Summary: `results/kmer_sphere_v17_robustness_summary.json`
- Figure: `results/kmer_sphere_v17_robustness_summary.png`
- Code: `kmer_sphere_v17_robustness_envelope.py`

