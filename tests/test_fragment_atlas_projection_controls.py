import unittest

from pilot import reverse_complement
from scripts.fragment_atlas_projection_controls import paired_routes, read_signature, tile
from scripts.fragment_whole_scaling import fixture


class ProjectionSpecificityTests(unittest.TestCase):
    def test_directional_ports_and_tile_are_reverse_complement_consistent(self):
        read = fixture("structure_1").templates[1][100:250]
        forward = [read_signature(read, view) for view in (0, 1)]
        backward = [read_signature(reverse_complement(read), view) for view in (0, 1)]
        self.assertEqual(backward, [tuple(p ^ 1 for p in reversed(v)) for v in forward])
        self.assertEqual(tile(forward[0][1], forward[1][1]), tile(backward[0][1], backward[1][1]))

    def test_attributable_fork_needs_same_tile_and_incoming_but_different_outgoing(self):
        a = (15, ((1, 2, 9), (3, 5, 10)))
        self.assertTrue(paired_routes((a, (15, ((1, 4, 9), (3, 5, 10))))))
        self.assertFalse(paired_routes((a, (16, ((1, 4, 9), (3, 5, 10))))))
        self.assertFalse(paired_routes((a, (15, ((2, 4, 9), (3, 5, 10))))))
        self.assertFalse(paired_routes((a, (15, ((1, 2, 99), (3, 5, 14))))))
