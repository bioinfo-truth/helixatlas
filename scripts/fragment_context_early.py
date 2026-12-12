"""Probe alternate contexts as complete paired layouts reach a frontier."""

from dataclasses import replace
from time import perf_counter

from scripts.fragment_context_morphology import compare_context_frames, find_frontier_contacts
from scripts.fragment_occurrence import infer_occurrences
from scripts.fragment_real_fastq import _MaskedPostings, make_index, recruit, seed_offset, summarize_fit


class EarlyContextProbe:
    def __init__(self, seed, pool, raw_indexes, config, *, k, stride, maximum_context, shared_index=None,
                 grouped_recruitment=None):
        self.seed = seed
        self.pool = pool
        self.raw_indexes = raw_indexes
        self.config = config
        self.k = k
        self.stride = stride
        self.maximum_context = maximum_context
        self.shared_index = shared_index
        self.grouped_recruitment = grouped_recruitment
        self.shape_operations = 0
        self.probe_operations = 0
        self.shape_seconds = 0.0
        self.probe_seconds = 0.0
        self.probe_index_seconds = 0.0
        self.budget_reached = False
        self.latest = {}
        self.probes = {}

    def __call__(self, depth, compact, root, frontier, observations, owners, geometry_operations):
        remaining = self.config.budget - self.shape_operations
        if remaining < 1:
            self.budget_reached = True
            return
        started = perf_counter()
        shape = find_frontier_contacts(self.seed, root, frontier, observations, overlap=self.config.overlap,
                                       maximum_hops=depth, budget=remaining, minimum_continuation_starts=1)
        self.shape_seconds += perf_counter() - started
        self.shape_operations += shape.operations
        if shape.status == "context_shape_budget":
            self.budget_reached = True
            return
        self.latest[compact] = [(contact, owners) for contact in shape.contacts]
        for contact in shape.contacts:
            bridge = frozenset(name for layout in contact.bridge for name in owners[layout.molecule])
            if bridge in self.probes:
                continue
            if self.probe_operations >= self.config.budget:
                self.budget_reached = True
                break
            for layout in contact.continuation:
                if layout.molecule in bridge:
                    continue
                distal = self.pool[self.raw_indexes[layout.molecule]]
                offset = seed_offset(distal, self.config.overlap)
                if offset is None or offset != layout.starts[1] - layout.starts[0]:
                    continue
                self.probes[bridge] = self._probe(distal, bridge, depth, geometry_operations)
                break

    def _recognize(self, seed, pool, index, excluded_ids):
        if self.grouped_recruitment is not None:
            context, swapped, _, status = self.grouped_recruitment.recruit(
                seed, self.config.overlap, self.maximum_context, seed_is_observation=True, excluded_ids=excluded_ids)
        else:
            context, swapped, _, status = recruit(seed, pool, index, self.k, self.config.overlap,
                                                 self.maximum_context, seed_is_observation=True)
        report = {"status": status, "placement_groups": []}
        if status == "bounded":
            remaining = self.config.budget - self.probe_operations
            if remaining < 1:
                self.budget_reached = True
                return report | {"status": "context_probe_budget"}, set()
            fit = infer_occurrences(seed, context, replace(self.config, budget=remaining),
                                    recognition_only=True, seed_mate_offset=seed_offset(seed, self.config.overlap),
                                    seed_is_observation=True)
            self.probe_operations += fit.inference.growth.operations
            self.budget_reached |= fit.inference.growth.status == "resource_unresolved"
            report = summarize_fit(fit, swapped, False)
            report["placement_groups"] = [group | {"starts": starts} for group in report["placement_groups"]
                                          for starts in group["locally_proved_starts"]]
        return report, {row.pair_id for row in context}

    def _probe(self, alternate, bridge, depth, geometry_operations):
        started = perf_counter()
        index_started = perf_counter()
        if self.grouped_recruitment is not None:
            pool, index = self.pool, None
        elif self.shared_index is None:
            pool = tuple(row for row in self.pool if row.pair_id not in bridge)
            index = make_index(pool, self.k, self.stride)
        else:
            pool = self.pool
            index = _MaskedPostings(self.shared_index, {self.raw_indexes[name] for name in bridge})
        self.probe_index_seconds += perf_counter() - index_started
        near, near_ids = self._recognize(self.seed, pool, index, bridge)
        far, far_ids = self._recognize(alternate, pool, index, bridge)
        near_groups, far_groups = near["placement_groups"], far["placement_groups"]
        shared = near_ids & far_ids
        frame_status, frames = compare_context_frames(near, far, length=len(self.seed.r1))
        separate_context = (near["status"] == far["status"] == "bounded_complete" and not shared
                            and any(group["representative"] != self.seed.pair_id for group in near_groups)
                            and any(group["representative"] != alternate.pair_id for group in far_groups))
        far_proved = {name for group in far_groups for name in group["physical_ids"]}
        self.probe_seconds += perf_counter() - started
        return {"depth": depth, "geometry_operations_at_probe": geometry_operations, "alternate_seed": alternate.pair_id,
                "near_status": near["status"], "alternate_status": far["status"], "shared_recruited": len(shared),
                "frame_status": frame_status, "relative_frame_count": len(frames),
                "two_separate_contexts_supported": separate_context, "alternate_proved_ids": sorted(far_proved)}

    def report(self, fit):
        contacts = []
        provisional = set()
        for contact, owners in self.latest.get(fit.capacity_mode == "compressed", ()):
            bridge = frozenset(name for layout in contact.bridge for name in owners[layout.molecule])
            probe = self.probes.get(bridge)
            alternatives = {owner for layout in contact.continuation for owner in owners[layout.molecule]}
            if probe is not None and probe["two_separate_contexts_supported"]:
                provisional.update(alternatives.intersection(probe["alternate_proved_ids"]))
            contacts.append({"paired_starts": contact.paired_starts, "bridge_physical_ids": sorted(bridge),
                             "continuation_physical_ids": sorted(alternatives), "probe": probe})
        return {"contacts": contacts, "provisional_seed_context_ids": sorted(provisional),
                "budget_reached": self.budget_reached, "shape_operations": self.shape_operations,
                "probe_geometry_operations": self.probe_operations, "shape_seconds": self.shape_seconds,
                "probe_seconds": self.probe_seconds, "probe_index_seconds": self.probe_index_seconds,
                "probe_index_mode": ("grouped_reused" if self.grouped_recruitment is not None else
                                     "reused" if self.shared_index is not None else "rebuilt")}
