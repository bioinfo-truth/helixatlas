# V21f2 preregistration: ordered fragment traversal likelihood

Issue: https://github.com/bioinfo-truth/helixatlas/issues/32

Contract: `results/kmer_sphere_v21f2_ordered_traversal_contract.json`

V21f failed at 42/54 despite generating the exact repeat truth in all 18/18 cells.
V21f2 tests one new evidence channel: the number of independent fragments in which a
single mate contains the complete candidate entrance-to-exit sequence in order.  The
candidate length is not supplied or constrained; support is found from the observed
read sequence alone.  A fragment counts once even if both mates contain the path.

Only V21b development genomes and the frozen 4x/220 bp screening slice are used.
The V21f candidate generator, quality model, and soft pair geometry remain fixed.  A
small grid crosses ordered-span weight and the existing repeat-deviance weight.  No
minimum spanning-read veto is allowed because shorter reads and gapped libraries may
lack such a read even when other evidence is sufficient.

Selection first requires no-target false alternates at most 2% and pooled non-repeat
recovery of 100%, then maximizes complete-observability exact and repeat recovery.
The selected configuration is rerun once with broken mate links.

## Exit rule

- complete-observability exact recovery at least 80%;
- pooled non-repeat exact recovery 100%;
- repeat exact recovery at least 25%;
- no-target false alternate rate at most 2%;
- correct pairing strictly better than broken links;
- peak RSS below 2 GiB.

Pass unblocks V21g / #24.  Failure leaves heldout and V22 sealed.

