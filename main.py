# Fastest Python 3.13 Maze Shortest-Path Solver (make.fun entry).
#
# Reads one test file holding one or more mazes separated by a single empty
# line (no count line; each maze is R lines of C characters from "#.SE",
# exactly one S and one E) from <input>/<id>.in and writes one answer per
# maze to <output>/<id>.out: the fewest 4-directional steps from S to E, or
# -1 if unreachable. <input>/<output> come from MAKEFUN_INPUT_DIR /
# MAKEFUN_OUTPUT_DIR, falling back to /input and /output; with no .in file
# present it reads stdin and writes stdout.
#
# Python 3.13, standard library only, no network.
#
# Speed design (hybrid, chosen per maze from measured features):
#   * No walls at all: the answer is the Manhattan distance.
#   * Large, sparse mazes whose S-E Manhattan distance is short relative to
#     the grid: bitset BFS. The open cells are one Python int (one bit per
#     cell, wall-padded so shifts never wrap a row); each BFS level is a
#     handful of C-level big-int shifts/ands over the whole grid, which
#     beats per-cell Python when the path is near-Manhattan (open grids,
#     1-2% walls, random walls up to ~30%). A level cap of 1.35x Manhattan
#     + 64 bounds the loss if the true path detours far beyond Manhattan
#     (barrier mazes, a shut-in exit): past the cap it falls back to the
#     cell search below, so bitset can never blow up on long corridors.
#   * Everything else (perfect/looped mazes, serpentines, dense walls,
#     small mazes, S/E close together): bidirectional BFS over a flat
#     wall-padded grid. One signed distance list serves both sides
#     (>0: dist from S + 1, <0: -(dist from E + 1), 0: unvisited); each
#     round expands one level of the smaller frontier, so a start or exit
#     shut in a small pocket ends the search almost at once. Frontier
#     levels are plain lists; the level depth is known, so the hot loop
#     does no per-cell distance lookup for the cell being expanded, and
#     checks the distance list before the grid so visited neighbours cost
#     one lookup.
#   * Parsing is bytes throughout: split on the empty-line separator,
#     split rows, join with padding -- all C-level, no per-character work.

import os
import sys

# '#' -> '0', everything else -> '1', for building the bitset open mask.
_TRANS = bytes(48 if i == 35 else 49 for i in range(256))


def _padded(rows, c):
    w = c + 2
    return b"#" * w + b"#" + b"##".join(rows) + b"#" + b"#" * w


def _bidir(g, w, s, e):
    """Bidirectional BFS on a wall-padded flat grid; s/e are flat indices."""
    dist = [0] * len(g)
    dist[s] = 1
    dist[e] = -1
    fs = [s]
    fe = [e]
    ds = 0
    de = 0
    while fs and fe:
        if ds + de >= 500 and len(fs) <= 4 and len(fe) <= 4:
            return _queue_finish(g, w, dist, fs, ds)
        if len(fs) <= len(fe):
            nd = ds + 2
            nf = []
            ap = nf.append
            for u in fs:
                v = u - 1
                d = dist[v]
                if d == 0:
                    if g[v] != 35:
                        dist[v] = nd
                        ap(v)
                elif d < 0:
                    return ds - d
                v = u + 1
                d = dist[v]
                if d == 0:
                    if g[v] != 35:
                        dist[v] = nd
                        ap(v)
                elif d < 0:
                    return ds - d
                v = u - w
                d = dist[v]
                if d == 0:
                    if g[v] != 35:
                        dist[v] = nd
                        ap(v)
                elif d < 0:
                    return ds - d
                v = u + w
                d = dist[v]
                if d == 0:
                    if g[v] != 35:
                        dist[v] = nd
                        ap(v)
                elif d < 0:
                    return ds - d
            fs = nf
            ds += 1
        else:
            nd = -(de + 2)
            nf = []
            ap = nf.append
            for u in fe:
                v = u - 1
                d = dist[v]
                if d == 0:
                    if g[v] != 35:
                        dist[v] = nd
                        ap(v)
                elif d > 0:
                    return de + d
                v = u + 1
                d = dist[v]
                if d == 0:
                    if g[v] != 35:
                        dist[v] = nd
                        ap(v)
                elif d > 0:
                    return de + d
                v = u - w
                d = dist[v]
                if d == 0:
                    if g[v] != 35:
                        dist[v] = nd
                        ap(v)
                elif d > 0:
                    return de + d
                v = u + w
                d = dist[v]
                if d == 0:
                    if g[v] != 35:
                        dist[v] = nd
                        ap(v)
                elif d > 0:
                    return de + d
            fe = nf
            de += 1
    return -1


def _queue_finish(g, w, dist, fs, ds):
    """Finish a narrow-corridor search from the S frontier with a plain
    queue (cheaper per level than frontier lists when both frontiers stay
    a few cells wide for thousands of levels, e.g. serpentines). Contact
    with an E-visited cell returns ds + de + 1 by the same invariant as
    the bidirectional loop: a frontier cell is never E-visited, so the
    E-visited neighbour it touches sits exactly at E's frontier depth."""
    q = fs
    head = 0
    level_end = len(q)
    d = ds
    ap = q.append
    while head < len(q):
        if head == level_end:
            d += 1
            level_end = len(q)
        u = q[head]
        head += 1
        nd = d + 2
        v = u - 1
        dv = dist[v]
        if dv == 0:
            if g[v] != 35:
                dist[v] = nd
                ap(v)
        elif dv < 0:
            return d - dv
        v = u + 1
        dv = dist[v]
        if dv == 0:
            if g[v] != 35:
                dist[v] = nd
                ap(v)
        elif dv < 0:
            return d - dv
        v = u - w
        dv = dist[v]
        if dv == 0:
            if g[v] != 35:
                dist[v] = nd
                ap(v)
        elif dv < 0:
            return d - dv
        v = u + w
        dv = dist[v]
        if dv == 0:
            if g[v] != 35:
                dist[v] = nd
                ap(v)
        elif dv < 0:
            return d - dv
    return -1


def _bitset(rows, r, c, s, e, cap):
    """Bitset BFS from S; returns the distance, -1, or None past cap levels."""
    w = c + 2
    pad = b"0" * w
    flat = pad + b"0" + b"00".join(row.translate(_TRANS) for row in rows) \
        + b"0" + pad
    openm = int(flat, 2)
    n = len(flat)
    f = 1 << (n - 1 - s)
    target = 1 << (n - 1 - e)
    avail = openm & ~f
    d = 0
    while f:
        if f & target:
            return d
        if d >= cap:
            return None
        f = ((f >> 1) | (f << 1) | (f << w) | (f >> w)) & avail
        avail &= ~f
        d += 1
    return -1


def _solve_maze(block):
    rows = block.split(b"\n")
    r = len(rows)
    c = len(rows[0])
    n = r * c
    if n >= 3000:
        # Locate S and E (C-level scans) for the strategy decision.
        si = block.find(83)
        sr = block.count(10, 0, si)
        sc = si - block.rfind(10, 0, si) - 1
        ei = block.find(69)
        er = block.count(10, 0, ei)
        ec = ei - block.rfind(10, 0, ei) - 1
        manh = abs(sr - er) + abs(sc - ec)
        walls = block.count(35)
        if walls == 0:
            return manh
        w = c + 2
        s = (sr + 1) * w + sc + 1
        e = (er + 1) * w + ec + 1
        # Bitset cost ~ levels x grid bits; cell BFS cost ~ open cells
        # visited. Measured crossover on this class of machine: bitset
        # wins when manh * n < ~2600 x estimated visited cells, for wall
        # density up to ~0.32 (denser grids detour more and visit fewer
        # open cells, favouring the cell search).
        if walls * 100 <= 32 * n and manh >= 32:
            visited = n - walls
            visited //= 2
            diamond = manh * manh // 2 + manh
            if diamond < visited:
                visited = diamond
            if manh * n < 2600 * visited:
                ans = _bitset(rows, r, c, s, e, manh * 27 // 20 + 64)
                if ans is not None:
                    return ans
        return _bidir(_padded(rows, c), w, s, e)
    # Small maze: find S/E in the padded grid directly.
    w = c + 2
    g = _padded(rows, c)
    return _bidir(g, w, g.find(83), g.find(69))


def solve(data):
    """Solve every maze in one test file (bytes); return answer bytes."""
    if data.endswith(b"\n"):
        data = data[:-1]
    if not data:
        return b""
    out = [str(_solve_maze(block)) for block in data.split(b"\n\n")]
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    in_name = None
    try:
        for name in os.listdir(in_dir):
            if name.endswith(".in"):
                in_name = name
                break
    except OSError:
        in_name = None
    if in_name is not None:
        with open(in_dir + "/" + in_name, "rb") as f:
            data = f.read()
        result = solve(data)
        try:
            os.makedirs(out_dir, exist_ok=True)
        except OSError:
            pass
        with open(out_dir + "/" + in_name[:-3] + ".out", "wb") as f:
            f.write(result)
    else:
        data = sys.stdin.buffer.read()
        if data:
            sys.stdout.buffer.write(solve(data))


if __name__ == "__main__":
    main()
