"""Pure-Python tests: run with `python -m unittest discover -s tests -p test_core.py`."""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from line_node_processor.core.chainage import Route, measure  # noqa: E402
from line_node_processor.core.kp import format_kp, parse_kp, parse_kp_list, parse_ranges  # noqa: E402
from line_node_processor.core.naming import UniqueNames, safe_filename  # noqa: E402


def kps(route, *a, **k):
    return [round(n.kp, 6) for n in route.nodes(*a, **k)]


class TestChainage(unittest.TestCase):
    def test_interval_and_end(self):
        r = Route([(1, [(0, 0), (25, 0)])])
        self.assertEqual(kps(r, 10, False), [0, 10, 20, 25])

    def test_exact_multiple_has_no_duplicate_end(self):
        r = Route([(1, [(0, 0), (30, 0)])])
        n = r.nodes(10, True)
        self.assertEqual([x.kind for x in n], ["start", "interval", "interval", "end"])

    def test_no_drift_on_long_lines(self):
        r = Route([(1, [(0, 0), (100000, 0)])])
        k = kps(r, 0.1, False)
        self.assertEqual(len(k), 1000001)
        self.assertEqual(k[777777], 77777.7)

    def test_self_crossing_route(self):
        r = Route([(1, [(0, 0), (100, 0), (100, 50), (50, 50), (50, -50)])])
        node = [n for n in r.nodes(250, False) if abs(n.kp - 250) < 1e-9][0]
        self.assertAlmostEqual(node.x, 50)
        self.assertAlmostEqual(node.y, 0)

    def test_closed_ring_end(self):
        r = Route([(1, [(0, 0), (100, 0), (100, 100), (0, 100), (0, 0)])])
        self.assertEqual(kps(r, 0), [0, 100, 200, 300, 400])

    def test_vertices_keep_exact_kp(self):
        r = Route([(1, [(0, 0), (1234.56, 0), (2000, 0)])])
        self.assertIn(1234.56, kps(r, 10, True))

    def test_reverse_and_start(self):
        r = Route([(1, [(0, 0), (10, 0), (30, 0)])], kp_start=1000, reverse=True)
        n = r.nodes(0)
        self.assertEqual([(x.x, x.kp) for x in n], [(30, 1000), (10, 1020), (0, 1030)])

    def test_align_to_round_kp(self):
        r = Route([(1, [(0, 0), (250, 0)])], kp_start=123.4)
        self.assertEqual(kps(r, 100, False, True), [123.4, 200, 300, 373.4])
        self.assertEqual(kps(r, 100, False, False), [123.4, 223.4, 323.4, 373.4])

    def test_connected_parts_are_continuous(self):
        r = Route([("a", [(0, 0), (15, 0)]), ("b", [(15, 0), (40, 0)])])
        self.assertEqual(kps(r, 10, False), [0, 10, 20, 30, 40])
        self.assertEqual(kps(r, 10, True), [0, 10, 15, 20, 30, 40])
        self.assertEqual(r.gaps, [])

    def test_target_on_joint_not_duplicated(self):
        r = Route([("a", [(0, 0), (20, 0)]), ("b", [(20, 0), (40, 0)])])
        self.assertEqual(kps(r, 10, True), [0, 10, 20, 30, 40])
        self.assertEqual(kps(r, 10, False), [0, 10, 20, 30, 40])

    def test_gap_breaks_distance_not_chainage(self):
        r = Route([("a", [(0, 0), (20, 0)]), ("b", [(50, 0), (70, 0)])])
        n = r.nodes(10, True)
        measure(r, n, False)
        self.assertEqual([x.kp for x in n], [0, 10, 20, 20, 30, 40])
        self.assertIsNone(n[3].distance)
        self.assertEqual(r.gaps[0].size, 30)
        self.assertFalse(r.gaps[0].maybe_reversed)

    def test_reversed_part_is_flagged(self):
        r = Route([("a", [(0, 0), (20, 0)]), ("b", [(40, 0), (20, 0)])])
        self.assertTrue(r.gaps[0].maybe_reversed)

    def test_degenerate(self):
        self.assertEqual(Route([(1, [(5, 5), (5, 5)])]).nodes(10), [])
        self.assertEqual(Route([]).nodes(10), [])


class TestMeasure(unittest.TestCase):
    def test_3d_length_is_not_rounded_per_segment(self):
        r = Route([(1, [(0, 0), (10000, 0)])])
        n = r.nodes(10, False)
        for i, x in enumerate(n):
            x.elev = 3.0 * i
        st = measure(r, n, True)
        self.assertAlmostEqual(st.length3d, 1000 * math.hypot(10, 3), 6)

    def test_distance_sums_to_kp_around_bends(self):
        r = Route([(1, [(0, 0), (15, 0), (15, 15)])])
        n = r.nodes(10, False)
        measure(r, n, False)
        self.assertAlmostEqual(sum(x.distance or 0 for x in n), 30)

    def test_missing_elevation(self):
        r = Route([(1, [(0, 0), (30, 0)])])
        n = r.nodes(10, False)
        for x, z in zip(n, (0, None, 0, 10)):
            x.elev = z
        st = measure(r, n, True)
        self.assertEqual((st.missing, st.fallback2d), (1, 20))
        self.assertAlmostEqual(st.length3d, 20 + math.hypot(10, 10))
        self.assertEqual(st.kp_max, 30)

    def test_azimuth(self):
        r = Route([(1, [(0, 0), (0, 10), (10, 10), (10, 0), (0, 0)])])
        n = r.nodes(0)
        measure(r, n, False)
        self.assertEqual([x.azimuth for x in n], [None, 0, 90, 180, 270])


class TestLocate(unittest.TestCase):
    def test_offset_sign(self):
        r = Route([(1, [(0, 0), (100, 0)])], kp_start=1000)  # heading east: south is right
        a, b = r.locate(40, -5), r.locate(40, 5)
        self.assertEqual((a.kp, a.offset, b.offset, a.beyond_end), (1040, 5, -5, False))
        rev = Route([(1, [(0, 0), (100, 0)])], reverse=True).locate(40, -5)
        self.assertEqual((rev.kp, rev.offset), (60, -5))

    def test_beyond_end(self):
        r = Route([(1, [(0, 0), (100, 0)])])
        self.assertTrue(r.locate(103, 4).beyond_end)
        self.assertTrue(r.locate(-3, 4).beyond_end)
        self.assertEqual(r.locate(103, 4).offset, -5)
        self.assertFalse(r.locate(100, 4).beyond_end)

    def test_outer_corner_side(self):
        r = Route([(1, [(0, 0), (100, 0), (100, 100)])])  # left turn; outside is right
        for p in ((101, -1), (110, -1), (101, -30)):
            loc = r.locate(*p)
            self.assertEqual(loc.kp, 100)
            self.assertGreater(loc.offset, 0)

    def test_matches_brute_force(self):
        import random
        rnd = random.Random(4)
        pts = [(0.0, 0.0)]
        for _ in range(400):
            pts.append((pts[-1][0] + rnd.uniform(-5, 12), pts[-1][1] + rnd.uniform(-9, 9)))
        r = Route([(1, pts[:150]), (2, pts[149:])])
        dense = [r.point_at(r.length * i / 40000) for i in range(40001)]
        for _ in range(25):
            x, y = rnd.uniform(-50, 1500), rnd.uniform(-150, 150)
            brute = min(math.dist((x, y), d[:2]) for d in dense)
            self.assertAlmostEqual(abs(r.locate(x, y).offset), brute, delta=0.1)

    def test_round_trip(self):
        r = Route([("a", [(0, 0), (30, 40)]), ("b", [(90, 40), (90, 90)])], kp_start=500)
        for s in (0, 12.5, 50, 77, 100):
            x, y, _, _ = r.point_at(s)
            self.assertAlmostEqual(r.locate(x, y).kp, 500 + s)
        self.assertIsNone(r.point_at(100.1))

    def test_cut(self):
        r = Route([("a", [(0, 0), (10, 0), (20, 0)]), ("b", [(20, 0), (30, 0)]), ("c", [(50, 0), (60, 0)])])
        self.assertEqual(r.cut(5, 25), [[(5, 0), (10, 0), (20, 0), (25, 0)]])
        self.assertEqual(r.cut(25, 35), [[(25, 0), (30, 0)], [(50, 0), (55, 0)]])
        self.assertEqual(r.cut(20, 20), [])


class TestBends(unittest.TestCase):
    def test_turn(self):
        r = Route([("a", [(0, 0), (0, 10), (10, 10)]), ("b", [(10, 10), (10, 30)])])
        n = r.nodes(0)
        r.analyse_bends(n, 0)
        self.assertEqual([x.turn for x in n], [None, 90, -90, None])

    def test_radius_of_circle(self):
        pts = [(200 * math.cos(a / 100), 200 * math.sin(a / 100)) for a in range(150)]
        r = Route([(1, pts)])
        n = r.nodes(7, False)
        r.analyse_bends(n, 20)
        self.assertIsNone(n[0].radius)
        self.assertTrue(all(abs(x.radius - 200) < 1 for x in n[4:-4]))
        s = Route([(1, [(0, 0), (100, 0)])])
        n = s.nodes(10)
        s.analyse_bends(n, 10)
        self.assertTrue(all(x.radius is None for x in n))

    def test_nothing_measured_across_gap(self):
        r = Route([("a", [(0, 0), (50, 0)]), ("b", [(60, 9), (60, 60)])])
        n = r.nodes(10)
        r.analyse_bends(n, 20)
        self.assertTrue(all(x.turn is None and x.radius is None for x in n))
        start_b = [x for x in n if x.part == 1][0]
        self.assertEqual(r.slope_points(start_b, 20)[0][1:], (60, 9))


class TestText(unittest.TestCase):
    def test_kp(self):
        self.assertEqual(format_kp(12345.6), "KP 12+345.6")
        self.assertEqual(format_kp(999.96), "KP 1+000.0")
        self.assertEqual(format_kp(0), "KP 0+000.0")
        self.assertEqual(format_kp(-50), "KP -0+050.0")
        self.assertEqual(format_kp(1234.56, 0), "KP 1+235")

    def test_parse(self):
        for t, v in (("KP 12+345.6", 12345.6), ("12+345", 12345), ("-0+050", -50), ("1234.5", 1234.5), ("1.5 km", 1500), ("k3＋200", 3200), (7, 7), ("abc", None), ("", None), (None, None)):
            self.assertEqual(parse_kp(t), v, t)
        self.assertEqual(parse_kp("1.5", 1000), 1500)
        self.assertEqual(parse_kp("1+500", 1000), 1500)
        self.assertEqual(parse_kp(1.5, 1000), 1500)
        self.assertEqual(parse_kp_list("0+100, 200；x\n3+000"), ([100, 200, 3000], ["x"]))
        self.assertEqual(parse_ranges("0+500 - 1+200; 2000~2300、KP 3+000 至 KP 3+100, 5"), ([(500, 1200), (2000, 2300), (3000, 3100)], ["5"]))
        self.assertEqual(parse_ranges("1.2-1.5km, 1.2 km - 1500 m, 0+100 - 1.5 km"), ([(1200, 1500), (1200, 1500), (100, 1500)], []))
        self.assertIsNone(parse_kp("1+1200"))
        self.assertEqual(parse_ranges("1+1200 - 3+000"), ([], ["1+1200 - 3+000"]))
        for v in (0, 12.3, 999.9, 45678.9, -50):
            self.assertAlmostEqual(parse_kp(format_kp(v)), v)

    def test_chinese_names_survive(self):
        self.assertEqual(safe_filename("東線"), "東線")
        self.assertEqual(safe_filename("海纜A/B:1"), "海纜A_B_1")
        self.assertEqual(safe_filename("CON"), "_CON")
        self.assertEqual(safe_filename("  "), "group")

    def test_unique(self):
        u = UniqueNames()
        self.assertEqual([u.take("A"), u.take("a"), u.take("A")], ["A", "a_2", "A_3"])
        u = UniqueNames()
        self.assertEqual([u.take("海纜編號甲", 10), u.take("海纜編號乙", 10)], ["海纜編", "海纜_2"])


if __name__ == "__main__":
    unittest.main()
