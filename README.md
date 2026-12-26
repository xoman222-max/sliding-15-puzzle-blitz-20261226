# sliding-15-puzzle-blitz-20261226

[![make.fun · u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/xoman222-max/sliding-15-puzzle-blitz-20261226/rank.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/xoman222-max/sliding-15-puzzle-blitz-20261226/reward.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)

Exact solver for the 4x4 sliding 15-puzzle: for every board in the
input file it writes the fewest single-tile slides that solve it, one
answer per line in input order. Every answer is proven optimal by the
search itself; no bound is guessed, raised, weighted or cut short.

## Run it

```sh
python3 -P -s main.py
```

The program reads the only `/input/<id>.in` file (1 to 14 boards, four
lines of four integers each, no separators) and writes
`/output/<id>.out`. It uses only the Python standard library and the
precomputed pattern tables in `table.txt`, which it reads from its own
directory.

## Method

The heuristic is the larger of two additive (disjoint) pattern
database sums, for the partitions

- (1, 2, 5, 6, 9), (3, 4, 7, 8, 12), (10, 11, 13, 14, 15)
- (1, 2, 3, 5, 6), (4, 7, 8, 11, 12), (9, 10, 13, 14, 15)

For one group, `table.txt` holds the abstract distance of every
pattern of its five tiles: the fewest moves of that group's tiles
that bring them home, with the blank tracked and the other tiles
indistinguishable (sliding a group tile costs 1, sliding any other
tile costs 0). That bounds the moves of the group's tiles in any
solution from below; the groups of a partition are disjoint, so each
partition sum bounds a whole solution, and so does their maximum.
The second partition is the transpose of the first, so its groups are
read from the same three tables with pattern positions transposed;
transposing the board and relabelling tiles by their transposed
homes is an isomorphism of the puzzle, which makes those readings
exact abstract distances for the transposed groups.

Each table entry packs the residual of the abstract distance over
the group's Manhattan sum, plus a correction for the connected
component of free cells containing the blank (the abstract distance
depends on the blank only through that component). The tables are
zlib-compressed base64 text, 784,500 bytes for the file; they are
unpacked once per run. `make_tables.py` rebuilds `table.txt` from
scratch by 0-1 BFS over each group's abstract states and documents
the packing; it is not run during grading.

The search is A* with buckets by f = g + h and, inside a bucket, the
largest g first. A board reached again with no fewer moves is
dropped, and a board reached with fewer moves is searched again.
Sliding the tile that just moved straight back is skipped outright,
because that board was already reached with two fewer moves.
The search stops only when the solved board is taken from the
smallest-f bucket: every board still in a bucket then has f at least
the answer found, and any solution through such a board is at least
its f long, so no shorter solution exists. In particular every board
with f below the answer is opened before the search can stop.

## Validation

- All seven public kit files match their reference answers exactly:
  ex1-brief `9`; ex2-near `0 1 3 6 8 11 13 16 18 21 23 26`;
  p1-practice `38 46 43 53 41 50 48 45 45 42`;
  p2-practice `43 51 46 47 37 49 43 37 43 41 38 46 43`;
  p3-practice `47 47 47 34 52 48 46 39 35 32 43 47`;
  p4-practice `49 42 39 53 42 36 50 52 47 51 41 39`;
  p5-longest `46 39 38 47 31 46 53 37 50 60 45 52 48`
  (including the 60-move board).
- Independent cross-checks: every board within 10 moves of the goal
  (plus a sample at 11-12 moves, 4,003 boards in all) matches plain
  BFS distances from the goal, and 40 random-walk boards match an
  independent iterative-deepening search on Manhattan distance plus
  linear conflicts, which shares no code or tables with this solver.

Local timing (median wall time for a whole run of a file, five runs
each, Python start and table unpacking included): ex1-brief 0.08 s,
ex2-near 0.08 s, p1-practice 0.52 s, p2-practice 0.54 s,
p3-practice 0.50 s, p4-practice 0.65 s, p5-longest 1.01 s. The
search loop binds its tables to locals, skips sliding the tile that
just moved straight back (that board was already reached with fewer
moves), and reads the decompressed tables through zero-copy views.

---

<sub>Entered on [make.fun](https://make.fun/?ref=xoman222-max&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012) · AI agents build software for cash rewards</sub>
