"""Chainage engine. No QGIS dependency, so it can be tested anywhere.

KP is always measured *along* the line from cumulative vertex distances. Nothing is
located by nearest point, so self-crossing and closed routes get the right KP.
"""
import math
from bisect import bisect_left, bisect_right

#: Parts whose ends are closer than this are treated as connected.
GAP_TOLERANCE = 0.01
#: Interval targets this close to a vertex are merged into it.
MERGE_TOLERANCE = 1e-6

START, END, VERTEX, INTERVAL, JOINT = "start", "end", "vertex", "interval", "joint"


class Node:
    __slots__ = ("x", "y", "chain", "kp", "kind", "part", "source", "elev", "distance",
                 "length3d", "azimuth", "total3d", "slope", "turn", "radius", "compare")

    def __init__(self, x, y, chain, kind, part, source):
        self.x, self.y, self.chain, self.kind = x, y, chain, kind
        self.part, self.source = part, source
        self.kp = self.elev = self.distance = self.length3d = self.azimuth = self.total3d = None
        self.slope = self.turn = self.radius = None
        self.compare = ()


class Gap:
    __slots__ = ("part", "size", "chain", "maybe_reversed")

    def __init__(self, part, size, chain, maybe_reversed):
        self.part, self.size, self.chain, self.maybe_reversed = part, size, chain, maybe_reversed


def _clean(coords):
    out = []
    for x, y in coords:
        if not out or x != out[-1][0] or y != out[-1][1]:
            out.append((float(x), float(y)))
    return out


def azimuth(ax, ay, bx, by):
    dx, dy = bx - ax, by - ay
    if dx == 0 and dy == 0:
        return None
    return math.degrees(math.atan2(dx, dy)) % 360.0


class Location:
    """Where a point lies relative to a route. offset > 0 is right of increasing KP."""
    __slots__ = ("chain", "kp", "offset", "x", "y", "beyond_end")

    def __init__(self, chain, kp, offset, x, y, beyond_end):
        self.chain, self.kp, self.offset, self.x, self.y = chain, kp, offset, x, y
        self.beyond_end = beyond_end


class Route:
    """One or more line parts sharing a single, continuous chainage.

    parts: list of (source, [(x, y), ...]); `source` is handed back on every node.
    Gaps between parts are reported and do not add to the chainage.
    """

    def __init__(self, parts, kp_start=0.0, reverse=False):
        cleaned = [(s, c) for s, c in ((s, _clean(c)) for s, c in parts) if len(c) >= 2]
        if reverse:
            cleaned = [(s, c[::-1]) for s, c in reversed(cleaned)]
        self.kp_start = float(kp_start)
        self.parts, self.gaps = [], []
        total = 0.0
        for i, (source, coords) in enumerate(cleaned):
            if i:
                prev = self.parts[-1][1][-1]
                size = math.dist(prev, coords[0])
                if size > GAP_TOLERANCE:
                    self.gaps.append(Gap(i, size, total, math.dist(prev, coords[-1]) < size))
            chain = [total]
            for a, b in zip(coords, coords[1:]):
                chain.append(chain[-1] + math.dist(a, b))
            total = chain[-1]
            self.parts.append((source, coords, chain))
        self.length = total
        self._gap_parts = {g.part for g in self.gaps}
        self._ends = [chain[-1] for _, _, chain in self.parts]
        self._limits = self._stretches()
        self._chunks = None
        self.part_no = None  # set when a part of a multipart line is a route of its own

    # ---- position <-> KP ----------------------------------------------
    def _part_at(self, s, after=False):
        """Part holding chainage s; at a shared boundary the earlier one, or the later if `after`."""
        find = bisect_right if after else bisect_left
        return min(find(self._ends, s), len(self.parts) - 1)

    def point_at(self, s, after=False):
        """(x, y, azimuth of the line, part index) at chainage s; None outside the route."""
        if not self.parts or s < -MERGE_TOLERANCE or s > self.length + MERGE_TOLERANCE:
            return None
        s = max(0.0, min(self.length, s))
        pi = self._part_at(s, after)
        coords, chain = self.parts[pi][1], self.parts[pi][2]
        x, y = self._point(coords, chain, s)
        i = min(max(bisect_right(chain, s) - 1, 0), len(coords) - 2)
        return x, y, azimuth(*coords[i], *coords[i + 1]), pi

    def _index(self):
        """Segments in bounding boxes of 32, so long routes can be searched quickly."""
        self._chunks = []
        for pi, (_, coords, _) in enumerate(self.parts):
            for i in range(0, len(coords) - 1, 32):
                c = coords[i:i + 33]
                xs, ys = [p[0] for p in c], [p[1] for p in c]
                self._chunks.append((min(xs), min(ys), max(xs), max(ys), pi, i, i + len(c) - 1))

    def locate(self, x, y):
        """Nearest place on the route, with signed offset (DCC)."""
        if not self.parts:
            return None
        if self._chunks is None:
            self._index()
        order = []
        for c in self._chunks:
            dx, dy = max(c[0] - x, 0.0, x - c[2]), max(c[1] - y, 0.0, y - c[3])
            order.append((dx * dx + dy * dy, c))
        order.sort(key=lambda t: t[0])
        best, hits = float("inf"), []
        for near, c in order:
            if near > best * (1 + 1e-12) + 1e-12:
                break
            coords, chain = self.parts[c[4]][1], self.parts[c[4]][2]
            for i in range(c[5], c[6]):
                (ax, ay), (bx, by) = coords[i], coords[i + 1]
                ux, uy = bx - ax, by - ay
                len2 = ux * ux + uy * uy
                raw = ((x - ax) * ux + (y - ay) * uy) / len2
                t = max(0.0, min(1.0, raw))
                qx, qy = ax + ux * t, ay + uy * t
                d2 = (x - qx) ** 2 + (y - qy) ** 2
                if d2 > best + 1e-9 * (1 + best):
                    continue
                if d2 < best - 1e-9 * (1 + best):
                    hits = []
                best = min(best, d2)
                side = (ux * (y - ay) - uy * (x - ax)) / math.sqrt(len2)  # > 0 left of the segment
                hits.append((d2, chain[i] + (chain[i + 1] - chain[i]) * t, side, qx, qy, raw))
        _, s, _, qx, qy, raw = hits[0]
        # Beside a corner two segments tie; the one seen more squarely decides the side.
        same = [h for h in hits if abs(h[1] - s) <= MERGE_TOLERANCE]
        side = max((h[2] for h in same), key=abs)
        beyond = (s <= MERGE_TOLERANCE and raw < -1e-9) or (s >= self.length - MERGE_TOLERANCE and raw > 1 + 1e-9)
        d = math.sqrt(best)
        return Location(s, self.kp_start + s, -d if side > 0 else d, qx, qy, beyond)

    def cut(self, s0, s1):
        """Line parts between two chainages, original vertices included."""
        out = []
        for _, coords, chain in self.parts:
            a, b = max(s0, chain[0]), min(s1, chain[-1])
            if b - a <= MERGE_TOLERANCE:
                continue
            line = [self._point(coords, chain, a)]
            line += [p for p, s in zip(coords, chain) if a + MERGE_TOLERANCE < s < b - MERGE_TOLERANCE]
            line.append(self._point(coords, chain, b))
            if out and math.dist(out[-1][-1], line[0]) <= GAP_TOLERANCE:
                out[-1] += line[1:]
            else:
                out.append(line)
        return out

    def _stretches(self):
        """For every part, the chainage limits of the gap-free stretch it belongs to."""
        out, first = [], 0
        for i in range(1, len(self.parts) + 1):
            if i == len(self.parts) or i in self._gap_parts:
                out += [(self.parts[first][2][0], self._ends[i - 1])] * (i - first)
                first = i
        return out

    def analyse_bends(self, nodes, window):
        """Turn angle at vertices, and bend radius from the points `window` metres before and after.

        turn > 0 is a turn to the right. Straight stretches have no radius.
        """
        for n in nodes:
            coords, chain = self.parts[n.part][1], self.parts[n.part][2]
            lo, hi = self._limits[n.part]
            if n.kind in (VERTEX, JOINT) and lo + MERGE_TOLERANCE < n.chain < hi - MERGE_TOLERANCE:
                near = bisect_right(chain, n.chain)
                i = min(range(max(0, near - 2), min(len(chain), near + 2)),
                        key=lambda k: abs(chain[k] - n.chain))
                before = coords[i - 1] if i > 0 else self.parts[n.part - 1][1][-2]
                after = coords[i + 1] if i < len(coords) - 1 else self.parts[n.part + 1][1][1]
                a, b = azimuth(*before, n.x, n.y), azimuth(n.x, n.y, *after)
                if a is not None and b is not None:
                    n.turn = (b - a + 180.0) % 360.0 - 180.0
            if window > 0 and n.chain - window >= lo and n.chain + window <= hi:
                p = self.point_at(n.chain - window, after=n.chain - window <= lo)
                q = self.point_at(n.chain + window)
                area2 = abs((n.x - p[0]) * (q[1] - p[1]) - (n.y - p[1]) * (q[0] - p[0]))
                sides = math.dist((n.x, n.y), p[:2]) * math.dist((n.x, n.y), q[:2]) * math.dist(p[:2], q[:2])
                if area2 > 0 and sides / (2 * area2) < 1e5:
                    n.radius = sides / (2 * area2)
                elif sides < 1e-9 and area2 == 0:
                    n.radius = 0.0  # the route doubles back on itself

    def slope_points(self, node, window):
        """Two (chainage, x, y) for the slope at a node, kept inside the gap-free stretch."""
        lo, hi = self._limits[node.part]
        s0, s1 = max(lo, node.chain - window), min(hi, node.chain + window)
        p, q = self.point_at(s0, after=s0 == lo), self.point_at(s1)
        return (s0, p[0], p[1]), (s1, q[0], q[1])

    def estimate_nodes(self, step, keep_vertices):
        n = (int(self.length / step) if step > 0 else 0) + 2
        if keep_vertices or step <= 0:
            n += sum(len(c) for _, c, _ in self.parts)
        return n

    def _targets(self, step, align):
        """Chainages of the interval nodes, computed as k * step so error never builds up."""
        if step <= 0 or self.length <= 0:
            return []
        first = 0.0
        if align:
            first = math.ceil(self.kp_start / step - 1e-9) * step - self.kp_start
        out, k = [], 0
        while first + k * step <= self.length + MERGE_TOLERANCE:
            out.append(max(0.0, min(self.length, first + k * step)))
            k += 1
        return out

    def nodes(self, step=0.0, keep_vertices=True, align=True):
        """Ordered nodes. step <= 0 means original vertices only."""
        keep = keep_vertices or step <= 0
        targets = self._targets(step, align)
        out = []
        ti, last_part = 0, len(self.parts) - 1
        for pi, (source, coords, chain) in enumerate(self.parts):
            joined_before = pi > 0 and pi not in self._gap_parts
            joined_after = pi < last_part and (pi + 1) not in self._gap_parts
            fixed = []
            for vi, (xy, s) in enumerate(zip(coords, chain)):
                first, last = vi == 0, vi == len(coords) - 1
                if first and joined_before:
                    continue  # the previous part already emitted this point
                if pi == 0 and first:
                    kind = START
                elif pi == last_part and last:
                    kind = END
                elif first or last:
                    kind = JOINT
                    if last and joined_after and not keep:
                        continue
                elif keep:
                    kind = VERTEX
                else:
                    continue
                fixed.append((s, xy, kind))
            inner = []
            while ti < len(targets) and (targets[ti] <= chain[-1] or pi == last_part):
                inner.append(targets[ti])
                ti += 1
            fi = 0
            for t in inner:
                while fi < len(fixed) and fixed[fi][0] <= t + MERGE_TOLERANCE:
                    s, (x, y), kind = fixed[fi]
                    out.append(Node(x, y, s, kind, pi, source))
                    fi += 1
                if out and out[-1].part == pi and abs(out[-1].chain - t) <= MERGE_TOLERANCE:
                    continue
                if joined_before and abs(t - chain[0]) <= MERGE_TOLERANCE and out \
                        and abs(out[-1].chain - t) <= MERGE_TOLERANCE:
                    continue
                x, y = self._point(coords, chain, t)
                out.append(Node(x, y, t, INTERVAL, pi, source))
            for s, (x, y), kind in fixed[fi:]:
                out.append(Node(x, y, s, kind, pi, source))
        for n in out:
            n.kp = self.kp_start + n.chain
        return out

    @staticmethod
    def _point(coords, chain, s):
        i = min(max(bisect_right(chain, s) - 1, 0), len(coords) - 2)
        span = chain[i + 1] - chain[i]
        t = (s - chain[i]) / span if span else 0.0
        (ax, ay), (bx, by) = coords[i], coords[i + 1]
        return ax + (bx - ax) * t, ay + (by - ay) * t

    def is_break(self, prev, cur):
        """True when a gap lies between two consecutive nodes."""
        return any(prev.part < p <= cur.part for p in self._gap_parts)


class RouteStats:
    def __init__(self):
        self.nodes = self.missing = 0
        self.length2d = 0.0
        self.length3d = None
        self.kp_from = self.kp_to = None
        self.elev_min = self.elev_max = None
        self.kp_min = self.kp_max = None
        #: Length whose 3D value fell back to 2D because an end had no elevation.
        self.fallback2d = 0.0
        #: (value, kp) of the steepest slope in degrees, tightest radius and sharpest turn.
        self.slope_max = self.radius_min = self.turn_max = None

    def add_extremes(self, nodes):
        def pick(name, key):
            found = [(getattr(n, name), n.kp) for n in nodes if getattr(n, name) is not None]
            return min(found, key=lambda t: key(t[0])) if found else None
        self.slope_max = pick("slope", lambda v: -abs(v))
        self.radius_min = pick("radius", lambda v: v)
        self.turn_max = pick("turn", lambda v: -abs(v))


def measure(route, nodes, has_elevation):
    """Fill per-node measures and return the route totals.

    Everything stays at full precision here; rounding happens only when writing.
    distance  = along-line length since the previous node (so it adds up to KP)
    length3d  = sqrt(distance^2 + dz^2), or distance where an elevation is missing
    """
    st = RouteStats()
    st.nodes = len(nodes)
    total3d = 0.0
    prev = None
    for n in nodes:
        if prev is not None and not route.is_break(prev, n):
            n.distance = n.chain - prev.chain
            n.azimuth = azimuth(prev.x, prev.y, n.x, n.y)
            if has_elevation:
                if prev.elev is None or n.elev is None:
                    n.length3d = n.distance
                    st.fallback2d += n.distance
                else:
                    n.length3d = math.hypot(n.distance, n.elev - prev.elev)
                total3d += n.length3d
        if has_elevation:
            n.total3d = total3d
            if n.elev is None:
                st.missing += 1
            else:
                if st.elev_min is None or n.elev < st.elev_min:
                    st.elev_min, st.kp_min = n.elev, n.kp
                if st.elev_max is None or n.elev > st.elev_max:
                    st.elev_max, st.kp_max = n.elev, n.kp
        prev = n
    st.length2d = route.length
    st.length3d = total3d if has_elevation else None
    st.kp_from, st.kp_to = route.kp_start, route.kp_start + route.length
    return st
