"""Compare molecular outputs and work against a saved scalar kernel on PE150 controls."""
from argparse import ArgumentParser
from collections import Counter
from dataclasses import replace
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys
from time import perf_counter
from unittest.mock import patch

from scripts import fragment_occurrence, fragment_stage4_controls
from scripts.fragment_context_end_to_end_synthetic import cases, SEEDS
from scripts.fragment_context_morphology_synthetic import paired, sequence_fixture
from scripts.fragment_context_morphology_validation import CONFIG
from scripts.fragment_integrated_local import integrated_window
from scripts.fragment_stage3_acceptance import write_json
from scripts.fragment_stage4_controls import complexity, phase_controls
from scripts.fragment_trunk_links import trunk_patches


def evidence(value):
    if isinstance(value, dict):
        return {k:evidence(v) for k,v in value.items() if not (k.endswith("seconds") or k=="paired_proof_operations")}
    if isinstance(value, (list,tuple)):
        return [evidence(v) for v in value]
    return value


def sparse_window(seed, observations, config=CONFIG):
    start = perf_counter()
    rows = {r.pair_id:r for r in (seed,*observations)}
    loaded = perf_counter()
    first, patch_rows, _ = trunk_patches({seed.pair_id:(seed.r1,seed.r2)},rows.values())
    indexed = perf_counter()
    window = integrated_window(seed, first[seed.pair_id], patch_rows[seed.pair_id], rows, config)
    end = perf_counter()
    allele, = (r for r in window["allele_support"] if r["site"]==50)
    assert window["status"]=="bounded_complete" and window["minimum_paths"]==2
    assert [(12,82),(20,90)] in allele["high_quality_paired_starts"].values()
    assert set(window["fragment_evidence"]["placements"]) == set(rows)-{seed.pair_id}
    return window,dict(ids=len(rows),load=loaded-start,index=indexed-loaded,local=end-indexed,
                       proof_operations=window["fragment_evidence"]["work"]["paired_proof_operations"],
                       rare_starts=[(12,82),(20,90)])


def validate(baseline):
    spec = spec_from_file_location("scalar_fragment_occurrence",baseline)
    old = module_from_spec(spec)
    sys.modules[spec.name] = old
    spec.loader.exec_module(old)
    source, _ = sequence_fixture(SEEDS[0])
    _, seed, reads, *_ = next(c for c in cases(SEEDS[0]) if c[0]=="sparse")
    ordinary, rare = reads[:4], reads[4:]
    panels = {}
    for copies in (1,4,16):
        main = [replace(row,pair_id=f"{row.pair_id}_{i}") for i in range(copies) for row in ordinary]
        panels[f"same_starts_{copies}"] = (*main,*rare)
    for count in (4,16,48):
        # Nested samples, spanning the same start interval in each tier.
        positions = [16,32,48,64]+[p for p in range(4,68,4) if p%16]+[p for p in range(1,68) if p%4]
        main = [paired(source, f"major_{s}",(s,s+70)) for s in positions[:count]]
        panels[f"staggered_{count}"] = (*main,*rare)
    result = {}
    old_windows = {}
    previous_phase = None
    for name,kernel in (("scalar",old._infer_occurrences),("shared",fragment_occurrence._infer_occurrences)):
        config = replace(CONFIG, share_positioned_starts=(name == "shared"))
        with (patch.object(fragment_occurrence,"_infer_occurrences",kernel),
              patch.object(fragment_stage4_controls,"CONFIG",config)):
            depth = {}
            for label, obs in panels.items():
                w, report = sparse_window(seed,obs,config)
                if name=="scalar":
                    old_windows[label]=evidence(w)
                elif evidence(w)!=old_windows[label]:
                    raise AssertionError(f"changed physical or sequence evidence in {label}")
                depth[label]=report
            fixed_reads = complexity()
            phases = [control for n in SEEDS for control in phase_controls(n)]
            biological = [evidence(c["phase"]) for c in phases]
            if previous_phase is not None and biological!=previous_phase:
                raise AssertionError("phase or bridge identity changed")
            previous_phase=biological
            result[name]=dict(fixed_structure=depth,fixed_reads=fixed_reads,
                              exhaustive_phases=len(phases),phase_families=dict(Counter(len(c["oracle"]) for c in phases)))
    fields=("raw_ids","frame","status","local_status","phase_pairs","unique_owners","sites","local_states")
    for a,b in zip(result["scalar"]["fixed_reads"],result["shared"]["fixed_reads"],strict=True):
        assert all(a[k]==b[k] for k in fields)
    return dict(baseline_sha256=sha256(baseline.read_bytes()).hexdigest(),**result)


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("baseline",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    write_json(args.output,validate(args.baseline))
