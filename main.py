"""Exact fastest solver for the 4x4 sliding 15-puzzle.

For each board in the input file this prints the fewest single-tile
slides that solve it.  The answer is proven by the search itself: it
is an A* search whose heuristic never overestimates, and it stops
only when the solved board is taken from the bucket with the smallest
f = g + h, so no shorter solution can exist (see below).

Heuristic: additive pattern databases for two partitions of the tiles,

    (1, 2, 5, 6, 9), (3, 4, 7, 8, 12), (10, 11, 13, 14, 15)
    (1, 2, 3, 5, 6), (4, 7, 8, 11, 12), (9, 10, 13, 14, 15)

The second partition is the transpose of the first.  For one group,
the abstract distance in table.txt (built by make_tables.py) is the
fewest moves of that group's tiles that bring them home, with the
blank tracked and the other tiles indistinguishable.  That is a lower
bound on the moves of that group's tiles in any solution; the groups
of a partition are disjoint, so a partition sum bounds the whole
solution, and so does the larger of the two sums.  A transposed group
is read from the corresponding first-partition table with its pattern
positions transposed, which is exact because transposing the board
and relabelling tiles by their transposed homes is an isomorphism of
the puzzle.

Search: A* with buckets by f and, inside a bucket, the largest g
first.  A board reached again with no fewer moves is dropped; a
board reached with fewer moves is searched again.  Sliding the tile
that just moved back is skipped, since that board was already reached
with fewer moves.  When the solved board (h = 0) is taken from the
smallest-f bucket, every other board still in a bucket has f at least
as large, and any solution through such a board is at least its f
long, so the length found is optimal.  No bound is guessed, raised or
cut short: every board with f below the answer is opened before the
search can stop.
"""

import array
import base64
import os
import sys
import zlib

GROUPS = [(1, 2, 5, 6, 9), (3, 4, 7, 8, 12), (10, 11, 13, 14, 15)]
GROUPS_T = [(1, 2, 3, 5, 6), (4, 7, 8, 11, 12), (9, 10, 13, 14, 15)]
# GROUPS_T[i] is the transpose of GROUPS[H_TO_G[i]].
H_TO_G = (0, 2, 1)
GOAL = 0x0FEDCBA987654321

# Transposed cell index, and the tile whose home is the transpose of
# each tile's home.
TRANS = tuple(col * 4 + row for row in range(4) for col in range(4))
TAU = tuple([0] + [TRANS[tile - 1] + 1 for tile in range(1, 16)])
BIT = tuple(1 << cell for cell in range(16))

NEIGH = []
for _cell in range(16):
    _row, _col = divmod(_cell, 4)
    _ns = []
    if _row > 0:
        _ns.append(_cell - 4)
    if _row < 3:
        _ns.append(_cell + 4)
    if _col > 0:
        _ns.append(_cell - 1)
    if _col < 3:
        _ns.append(_cell + 1)
    NEIGH.append(tuple((nb, TRANS[nb], BIT[nb], BIT[TRANS[nb]], 4 * nb)
                       for nb in _ns))
NEIGH = tuple(NEIGH)

# Manhattan distance from a cell to each tile's home: MD[tile*16+cell].
MD = [0] * 256
for _tile in range(1, 16):
    for _cell in range(16):
        MD[_tile * 16 + _cell] = (abs(_cell // 4 - (_tile - 1) // 4)
                                  + abs(_cell % 4 - (_tile - 1) % 4))

# Change in Manhattan distance when a tile slides from nb into blank:
# DMOVE[(tile << 8) | (blank << 4) | nb].
DMOVE = [0] * 4096
for _tile in range(1, 16):
    for _blank in range(16):
        for _nb in range(16):
            DMOVE[(_tile << 8) | (_blank << 4) | _nb] = (
                MD[_tile * 16 + _blank] - MD[_tile * 16 + _nb])

# Per tile: (combo, shift1, shift2), where combo = group1 * 3 + group2
# selects the branch in the search loop and the shifts are the tile's
# pattern-index shifts in the two partitions.
TINFO = [(0, 0, 0)] * 16
for _tile in range(1, 16):
    for _gi, _tiles in enumerate(GROUPS):
        if _tile in _tiles:
            _g1, _sh1 = _gi, 4 * _tiles.index(_tile)
    for _hi, _tiles in enumerate(GROUPS_T):
        if _tile in _tiles:
            _hi_found = _hi
    _g2 = H_TO_G[_hi_found]
    _inverse = TAU.index(_tile)
    TINFO[_tile] = (_g1 * 3 + _hi_found, _sh1,
                    4 * GROUPS[_g2].index(_inverse))


def _load_tables():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "table.txt")
    with open(path, "rb") as handle:
        blob = zlib.decompress(base64.b64decode(handle.read()))
    if sys.byteorder == "little":
        # Zero-copy views over the decompressed blob.
        words = memoryview(blob).cast("H")
        tables = [words[i * 1048576:(i + 1) * 1048576] for i in range(3)]
        occ = list(memoryview(blob[6291456:6553600]).cast("I"))
        return tables, occ
    tables = []
    offset = 0
    for _ in range(3):
        table = array.array("H")
        table.frombytes(blob[offset:offset + 2097152])
        table.byteswap()
        offset += 2097152
        tables.append(table)
    occ = array.array("I")
    occ.frombytes(blob[offset:offset + 262144])
    occ.byteswap()
    return tables, list(occ)


TAB, OCC = _load_tables()

# EXTRA[entry * 4 + code] is the extra for a packed table entry and a
# blank-component code, precomputed to keep the search loop short.
EXTRA = [((entry & 15) + ((entry >> (4 + 2 * code)) & 3) * 2)
         for entry in range(4096) for code in range(4)]

# A* buckets indexed by f * 128 + g, reused between boards of a file.
BUCKETS = [[] for _ in range(128 * 128)]
MAXG = [-1] * 128


def solve(board):
    """Fewest slides solving one board, given as 16 ints row by row."""
    pos = [0] * 16
    packed = 0
    for cell, tile in enumerate(board):
        pos[tile] = cell
        packed |= tile << (4 * cell)
    blank = pos[0]
    manhattan = 0
    for tile in range(1, 16):
        manhattan += MD[tile * 16 + pos[tile]]

    # Pattern index, occupancy mask and extra (abstract distance minus
    # the group's Manhattan sum) for the six groups: the three groups
    # of the first partition, then the three transposed groups.  The
    # heuristic is manhattan + max(sum of extras of each partition),
    # because the Manhattan sums of a partition add to the whole
    # board's Manhattan distance.
    idx = [0] * 6
    occ = [0] * 6
    extra = [0] * 6
    for gi, tiles in enumerate(GROUPS):
        index = 0
        mask = 0
        for slot, tile in enumerate(tiles):
            index |= pos[tile] << (4 * slot)
            mask |= BIT[pos[tile]]
        idx[gi] = index
        occ[gi] = mask
        code = OCC[mask] >> (2 * blank) & 3
        entry = TAB[gi][index]
        extra[gi] = EXTRA[entry * 4 + code]
    for hi in range(3):
        gi = H_TO_G[hi]
        index = 0
        mask = 0
        for slot, tile in enumerate(GROUPS[gi]):
            place = TRANS[pos[TAU[tile]]]
            index |= place << (4 * slot)
            mask |= BIT[place]
        idx[3 + hi] = index
        occ[3 + hi] = mask
        code = OCC[mask] >> (2 * TRANS[blank]) & 3
        entry = TAB[gi][index]
        extra[3 + hi] = EXTRA[entry * 4 + code]
    sum1 = extra[0] + extra[1] + extra[2]
    sum2 = extra[3] + extra[4] + extra[5]
    bound = manhattan + (sum1 if sum1 > sum2 else sum2)
    if bound == 0:
        return 0

    T0, T1, T2 = TAB
    occ_t = OCC
    extra_t = EXTRA
    neigh = NEIGH
    bit = BIT
    trans = TRANS
    tinfo = TINFO
    dmove = DMOVE
    goal = GOAL
    buckets = BUCKETS
    maxg = MAXG
    # The last node field packs g * 16 + previous blank cell; the root
    # has g = 0 and previous blank equal to its own blank, so no move
    # is skipped there.
    node = (packed, blank,
            idx[0], idx[1], idx[2], idx[3], idx[4], idx[5],
            occ[0], occ[1], occ[2], occ[3], occ[4], occ[5],
            extra[0], extra[1], extra[2], extra[3], extra[4], extra[5],
            manhattan, sum1, sum2, blank)
    buckets[bound * 128].append(node)
    maxg[bound] = 0
    seen = {packed: 0}
    cur = bound
    low_f = bound
    high_f = bound
    while True:
        while maxg[cur] < 0 or not buckets[cur * 128 + maxg[cur]]:
            if maxg[cur] >= 0:
                maxg[cur] -= 1
            else:
                cur += 1
        (packed, blank, i0, i1, i2, i3, i4, i5,
         o0, o1, o2, o3, o4, o5,
         e0, e1, e2, e3, e4, e5, manhattan, sum1, sum2,
         gp) = buckets[cur * 128 + maxg[cur]].pop()
        g = gp >> 4
        old = seen.get(packed)
        if old is not None and old < g:
            continue
        if packed == goal:
            # Leave the shared buckets empty for the next board.
            for f in range(low_f, high_f + 1):
                base = f * 128
                for gg in range(128):
                    if buckets[base + gg]:
                        buckets[base + gg].clear()
                maxg[f] = -1
            return g
        ng = g + 1
        ngp = ng * 16 + blank
        prev = gp & 15
        blank_shift = 4 * blank
        tblank = trans[blank]
        bit_blank = bit[blank]
        bit_tblank = bit[tblank]
        for nb, tnb, bit_nb, bit_tnb, sh_nb in neigh[blank]:
            if nb == prev:
                continue
            tile = packed >> sh_nb & 15
            child = packed ^ (tile << blank_shift) ^ (tile << sh_nb)
            old = seen.get(child)
            if old is not None and old <= ng:
                continue
            seen[child] = ng
            combo, sh1, sh2 = tinfo[tile]
            d1 = (blank - nb) << sh1
            d2 = (tblank - tnb) << sh2
            nman = manhattan + dmove[(tile << 8) | (blank << 4) | nb]
            if combo == 0:
                ni0 = i0 + d1
                no0 = o0 ^ bit_nb ^ bit_blank
                code = occ_t[no0] >> (2 * nb) & 3
                entry = T0[ni0]
                ne0 = extra_t[entry * 4 + code]
                nsum1 = sum1 - e0 + ne0
                ni3 = i3 + d2
                no3 = o3 ^ bit_tnb ^ bit_tblank
                code = occ_t[no3] >> (2 * tnb) & 3
                entry = T0[ni3]
                ne3 = extra_t[entry * 4 + code]
                nsum2 = sum2 - e3 + ne3
                node = (child, nb, ni0, i1, i2, ni3, i4, i5,
                        no0, o1, o2, no3, o4, o5,
                        ne0, e1, e2, ne3, e4, e5, nman, nsum1, nsum2, ngp)
            elif combo == 1:
                ni0 = i0 + d1
                no0 = o0 ^ bit_nb ^ bit_blank
                code = occ_t[no0] >> (2 * nb) & 3
                entry = T0[ni0]
                ne0 = extra_t[entry * 4 + code]
                nsum1 = sum1 - e0 + ne0
                ni4 = i4 + d2
                no4 = o4 ^ bit_tnb ^ bit_tblank
                code = occ_t[no4] >> (2 * tnb) & 3
                entry = T2[ni4]
                ne4 = extra_t[entry * 4 + code]
                nsum2 = sum2 - e4 + ne4
                node = (child, nb, ni0, i1, i2, i3, ni4, i5,
                        no0, o1, o2, o3, no4, o5,
                        ne0, e1, e2, e3, ne4, e5, nman, nsum1, nsum2, ngp)
            elif combo == 2:
                ni0 = i0 + d1
                no0 = o0 ^ bit_nb ^ bit_blank
                code = occ_t[no0] >> (2 * nb) & 3
                entry = T0[ni0]
                ne0 = extra_t[entry * 4 + code]
                nsum1 = sum1 - e0 + ne0
                ni5 = i5 + d2
                no5 = o5 ^ bit_tnb ^ bit_tblank
                code = occ_t[no5] >> (2 * tnb) & 3
                entry = T1[ni5]
                ne5 = extra_t[entry * 4 + code]
                nsum2 = sum2 - e5 + ne5
                node = (child, nb, ni0, i1, i2, i3, i4, ni5,
                        no0, o1, o2, o3, o4, no5,
                        ne0, e1, e2, e3, e4, ne5, nman, nsum1, nsum2, ngp)
            elif combo == 3:
                ni1 = i1 + d1
                no1 = o1 ^ bit_nb ^ bit_blank
                code = occ_t[no1] >> (2 * nb) & 3
                entry = T1[ni1]
                ne1 = extra_t[entry * 4 + code]
                nsum1 = sum1 - e1 + ne1
                ni3 = i3 + d2
                no3 = o3 ^ bit_tnb ^ bit_tblank
                code = occ_t[no3] >> (2 * tnb) & 3
                entry = T0[ni3]
                ne3 = extra_t[entry * 4 + code]
                nsum2 = sum2 - e3 + ne3
                node = (child, nb, i0, ni1, i2, ni3, i4, i5,
                        o0, no1, o2, no3, o4, o5,
                        e0, ne1, e2, ne3, e4, e5, nman, nsum1, nsum2, ngp)
            elif combo == 4:
                ni1 = i1 + d1
                no1 = o1 ^ bit_nb ^ bit_blank
                code = occ_t[no1] >> (2 * nb) & 3
                entry = T1[ni1]
                ne1 = extra_t[entry * 4 + code]
                nsum1 = sum1 - e1 + ne1
                ni4 = i4 + d2
                no4 = o4 ^ bit_tnb ^ bit_tblank
                code = occ_t[no4] >> (2 * tnb) & 3
                entry = T2[ni4]
                ne4 = extra_t[entry * 4 + code]
                nsum2 = sum2 - e4 + ne4
                node = (child, nb, i0, ni1, i2, i3, ni4, i5,
                        o0, no1, o2, o3, no4, o5,
                        e0, ne1, e2, e3, ne4, e5, nman, nsum1, nsum2, ngp)
            elif combo == 5:
                ni1 = i1 + d1
                no1 = o1 ^ bit_nb ^ bit_blank
                code = occ_t[no1] >> (2 * nb) & 3
                entry = T1[ni1]
                ne1 = extra_t[entry * 4 + code]
                nsum1 = sum1 - e1 + ne1
                ni5 = i5 + d2
                no5 = o5 ^ bit_tnb ^ bit_tblank
                code = occ_t[no5] >> (2 * tnb) & 3
                entry = T1[ni5]
                ne5 = extra_t[entry * 4 + code]
                nsum2 = sum2 - e5 + ne5
                node = (child, nb, i0, ni1, i2, i3, i4, ni5,
                        o0, no1, o2, o3, o4, no5,
                        e0, ne1, e2, e3, e4, ne5, nman, nsum1, nsum2, ngp)
            elif combo == 6:
                ni2 = i2 + d1
                no2 = o2 ^ bit_nb ^ bit_blank
                code = occ_t[no2] >> (2 * nb) & 3
                entry = T2[ni2]
                ne2 = extra_t[entry * 4 + code]
                nsum1 = sum1 - e2 + ne2
                ni3 = i3 + d2
                no3 = o3 ^ bit_tnb ^ bit_tblank
                code = occ_t[no3] >> (2 * tnb) & 3
                entry = T0[ni3]
                ne3 = extra_t[entry * 4 + code]
                nsum2 = sum2 - e3 + ne3
                node = (child, nb, i0, i1, ni2, ni3, i4, i5,
                        o0, o1, no2, no3, o4, o5,
                        e0, e1, ne2, ne3, e4, e5, nman, nsum1, nsum2, ngp)
            elif combo == 7:
                ni2 = i2 + d1
                no2 = o2 ^ bit_nb ^ bit_blank
                code = occ_t[no2] >> (2 * nb) & 3
                entry = T2[ni2]
                ne2 = extra_t[entry * 4 + code]
                nsum1 = sum1 - e2 + ne2
                ni4 = i4 + d2
                no4 = o4 ^ bit_tnb ^ bit_tblank
                code = occ_t[no4] >> (2 * tnb) & 3
                entry = T2[ni4]
                ne4 = extra_t[entry * 4 + code]
                nsum2 = sum2 - e4 + ne4
                node = (child, nb, i0, i1, ni2, i3, ni4, i5,
                        o0, o1, no2, o3, no4, o5,
                        e0, e1, ne2, e3, ne4, e5, nman, nsum1, nsum2, ngp)
            else:
                ni2 = i2 + d1
                no2 = o2 ^ bit_nb ^ bit_blank
                code = occ_t[no2] >> (2 * nb) & 3
                entry = T2[ni2]
                ne2 = extra_t[entry * 4 + code]
                nsum1 = sum1 - e2 + ne2
                ni5 = i5 + d2
                no5 = o5 ^ bit_tnb ^ bit_tblank
                code = occ_t[no5] >> (2 * tnb) & 3
                entry = T1[ni5]
                ne5 = extra_t[entry * 4 + code]
                nsum2 = sum2 - e5 + ne5
                node = (child, nb, i0, i1, ni2, i3, i4, ni5,
                        o0, o1, no2, o3, o4, no5,
                        e0, e1, ne2, e3, e4, ne5, nman, nsum1, nsum2, ngp)
            nf = ng + nman + (nsum1 if nsum1 > nsum2 else nsum2)
            buckets[(nf << 7) + ng].append(node)
            if ng > maxg[nf]:
                maxg[nf] = ng
            if nf < cur:
                cur = nf
            if nf < low_f:
                low_f = nf
            if nf > high_f:
                high_f = nf


def main(input_dir="/input", output_dir="/output"):
    names = [name for name in os.listdir(input_dir)
             if name.endswith(".in")]
    name = sorted(names)[0]
    with open(os.path.join(input_dir, name), "rb") as handle:
        numbers = list(map(int, handle.read().split()))
    answers = []
    for start in range(0, len(numbers), 16):
        answers.append(str(solve(numbers[start:start + 16])))
    out_name = name[:-3] + ".out"
    with open(os.path.join(output_dir, out_name), "w",
              encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
