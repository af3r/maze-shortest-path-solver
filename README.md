# Maze Shortest-Path Solver

![make.fun](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)
![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/af3r/maze-shortest-path-solver/rank.svg)
![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/af3r/maze-shortest-path-solver/reward.svg)

Entry for [Fastest Python 3.13 Maze Shortest-Path Solver](https://make.fun/c/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447) on make.fun.

`main.py` (Python 3.13, standard library only) reads a test file holding
one or more mazes separated by a single empty line (no count line; each
maze is R lines of C characters from `# . S E`, exactly one S and one E)
from `/input/<id>.in` (`MAKEFUN_INPUT_DIR` overrides; stdin if no `.in`
file) and writes, one per line to `/output/<id>.out`
(`MAKEFUN_OUTPUT_DIR` overrides), the fewest 4-directional steps from S
to E, or -1 if E is unreachable.

Method, chosen per maze from measured features (size, wall density,
S-E Manhattan distance):

- No walls: answer is the Manhattan distance.
- Large sparse mazes with a near-Manhattan path (open grids, few-percent
  walls, random walls up to ~30%): bitset BFS — the open cells are one
  Python int, one bit per cell, wall-padded so shifts never wrap a row;
  each BFS level is a few C-level big-int operations over the whole
  grid. A level cap of 1.35x Manhattan + 64 falls back to the cell
  search if the true path detours far beyond Manhattan, so long
  corridors cannot blow it up.
- Everything else (perfect/looped mazes, serpentines, dense walls,
  small mazes): bidirectional BFS over a flat wall-padded grid with one
  signed distance list for both sides, expanding the smaller frontier
  each round; a start or exit shut in a small pocket ends the search
  almost at once. Sustained narrow frontiers switch to a plain queue.

Local checks (Python 3.12, shared CPU, relative numbers only): the
three public examples byte-identical to the reference; ~6,100 randomized
mazes (1-row/1-column, no wall border, wall density 0-60%, up to
60k cells) matching an independent naive BFS oracle; synthetic
benchmarks per hidden-test category totalling about 2.3x faster than a
naive one-sided BFS reference on the same machine.

MIT licensed.
