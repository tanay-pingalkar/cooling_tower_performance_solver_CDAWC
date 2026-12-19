"""Check the ideal sheet shell and the illustrative downhill paths."""
import math
import unittest
from collections import Counter

import generate_miura as g


class DrainageGeometryTests(unittest.TestCase):
    def test_shell_is_closed(self):
        for height in (120., 1000.):
            mesh = g.sheet_mesh(height)
            points = [tuple(round(x, 6) for x in mesh[i:i+3])
                      for i in range(0, len(mesh), 3)]
            edges = Counter(tuple(sorted((points[i+j], points[i+(j+1) % 3])))
                            for i in range(0, len(points), 3) for j in range(3))
            self.assertTrue(all(count == 2 for count in edges.values()))
            self.assertAlmostEqual(min(p[2] for p in points), 0.)
            self.assertAlmostEqual(max(p[2] for p in points), height)

    def test_tracks_descend_to_bottom(self):
        for height in (120., 1000.):
            for path in g.paths(height):
                self.assertAlmostEqual(path[0][2], height)
                self.assertAlmostEqual(path[-1][2], 0.)
                self.assertTrue(all(a[2] > b[2] for a, b in zip(path, path[1:])))

    def test_assumed_films_leave_ideal_clearance(self):
        # Each facet has slope tan(theta) relative to the mean plane.
        bound = g.PITCH * math.cos(g.THETA) - g.THICKNESS - 2*g.FILM
        self.assertGreater(bound, 0.)


if __name__ == "__main__":
    unittest.main()
