"""Build table.txt for main.py.

The tables are additive (disjoint) pattern databases for the partition

    (1, 2, 5, 6, 9), (3, 4, 7, 8, 12), (10, 11, 13, 14, 15)

of the fifteen tiles.  For one group, an abstract state is the positions
of the group's five tiles together with the blank; the other ten tiles
are indistinguishable.  Sliding a group tile costs 1 and sliding any
other tile costs 0, so the abstract distance of a group is a lower bound
on the number of moves of that group's tiles in any solution.  The
three groups are disjoint, hence the sum of the three abstract
distances is a lower bound on the number of moves of a whole solution.

main.py also reads the same three tables for the transposed partition

    (1, 2, 3, 5, 6), (4, 7, 8, 11, 12), (9, 10, 13, 14, 15),

which is the image of the first partition under transposing the board
and relabelling each tile by the tile whose home is the transpose of
its home.  Transposition is an isomorphism of the puzzle, so a reading
of a transposed group from the corresponding table above, with the
pattern positions transposed, is exactly that group's abstract
distance.  The heuristic is the larger of the two partition sums.

Storage format, per group: one 16-bit entry for every base-16 pattern
index (the five tile positions as nibbles, 16**5 entries; entries with
a repeated position are unused and zero).  An entry packs

    bits 0..3    residual = (min over blank positions of the abstract
                 distance) - (Manhattan distance sum of the group)
    bits 4..11   four 2-bit corrections, one for each connected
                 component of the cells not occupied by the group,
                 in order of the component's smallest cell.  The
                 correction for the component containing the blank,
                 times two, added to the residual and to the Manhattan
                 sum, is the abstract distance for that blank position.
                 (The abstract distance depends on the blank only
                 through its component, because the blank moves for
                 free inside a component.)

After the three group tables comes a table indexed by a 16-bit
occupancy mask of five cells, packing the component code of every
cell in two bits per cell, so main.py can find the correction for the
blank's component with one lookup.

The whole blob is zlib-compressed and written as base64 text.
Running this script takes a few minutes; main.py never runs it.
"""

import array
import base64
import itertools
import os
import zlib
from collections import deque

GROUPS = [(1, 2, 5, 6, 9), (3, 4, 7, 8, 12), (10, 11, 13, 14, 15)]

NEIGH = []
for cell in range(16):
    row, col = divmod(cell, 4)
    ns = []
    if row > 0:
        ns.append(cell - 4)
    if row < 3:
        ns.append(cell + 4)
    if col > 0:
        ns.append(cell - 1)
    if col < 3:
        ns.append(cell + 1)
    NEIGH.append(tuple(ns))
NEIGH = tuple(NEIGH)


def abstract_distances(tiles):
    """0-1 BFS from the goal pattern over (pattern positions, blank).

    State index: nibble i is the position of tiles[i] for i in 0..4 and
    nibble 5 is the blank.  Returns an array('b') of size 16**6 with
    -1 for unreachable (repeated-position) states.
    """
    dist = array.array("b", [-1]) * (16 ** 6)
    goal = 0
    occupied = 0
    for i, tile in enumerate(tiles):
        goal |= (tile - 1) << (4 * i)
        occupied |= 1 << (tile - 1)
    queue = deque()
    for blank in range(16):
        if not occupied >> blank & 1:
            state = goal | blank << 20
            dist[state] = 0
            queue.append(state)
    while queue:
        state = queue.popleft()
        d = dist[state]
        p0 = state & 15
        p1 = state >> 4 & 15
        p2 = state >> 8 & 15
        p3 = state >> 12 & 15
        p4 = state >> 16 & 15
        blank = state >> 20 & 15
        occ = (1 << p0) | (1 << p1) | (1 << p2) | (1 << p3) | (1 << p4)
        for nb in NEIGH[blank]:
            if occ >> nb & 1:
                # A group tile slides into the blank: cost 1.
                if nb == p0:
                    slot = 0
                elif nb == p1:
                    slot = 1
                elif nb == p2:
                    slot = 2
                elif nb == p3:
                    slot = 3
                else:
                    slot = 4
                nxt = (state - (nb << (4 * slot)) + (blank << (4 * slot))
                       - (blank << 20) + (nb << 20))
                if dist[nxt] < 0 or d + 1 < dist[nxt]:
                    dist[nxt] = d + 1
                    queue.append(nxt)
            else:
                # Another tile slides into the blank: cost 0.
                nxt = state - (blank << 20) + (nb << 20)
                if dist[nxt] < 0 or d < dist[nxt]:
                    dist[nxt] = d
                    queue.appendleft(nxt)
    return dist


def components(occ):
    """Connected components of the free cells, smallest cell first.

    Returns a list of cell bitmasks.
    """
    free = ~occ & 0xFFFF
    seen = 0
    comps = []
    for cell in range(16):
        if free >> cell & 1 and not seen >> cell & 1:
            comp = 1 << cell
            while True:
                grown = comp | ((((comp & 0x7777) << 1)
                                 | ((comp & 0xEEEE) >> 1)
                                 | (comp << 4) | (comp >> 4)) & free)
                if grown == comp:
                    break
                comp = grown
            seen |= comp
            comps.append(comp)
    return comps


def group_table(tiles):
    """Pack one group's residual and blank-component corrections."""
    dist = abstract_distances(tiles)
    table = array.array("H", [0]) * (16 ** 5)
    for places in itertools.permutations(range(16), 5):
        index = (places[0] | places[1] << 4 | places[2] << 8
                 | places[3] << 12 | places[4] << 16)
        occ = 0
        manhattan = 0
        for i, tile in enumerate(tiles):
            occ |= 1 << places[i]
            manhattan += (abs(places[i] // 4 - (tile - 1) // 4)
                          + abs(places[i] % 4 - (tile - 1) % 4))
        # Abstract distance for each blank component, and its minimum.
        by_component = []
        for comp in components(occ):
            blank = (comp & -comp).bit_length() - 1
            by_component.append(dist[index | blank << 20])
        residual = min(by_component) - manhattan
        entry = residual
        for code, value in enumerate(by_component):
            correction = value - min(by_component)
            assert correction % 2 == 0 and 0 <= correction <= 6
            entry |= (correction // 2) << (4 + 2 * code)
        assert 0 <= residual <= 15
        table[index] = entry
    return table


def occupancy_table():
    """Component code of every cell, for every 5-cell occupancy mask."""
    table = array.array("I", [0]) * 65536
    for occ in range(65536):
        if bin(occ).count("1") != 5:
            continue
        packed = 0
        for code, comp in enumerate(components(occ)):
            cells = comp
            while cells:
                low = cells & -cells
                packed |= code << (2 * (low.bit_length() - 1))
                cells ^= low
        table[occ] = packed
    return table


def main():
    blob = b"".join(group_table(tiles).tobytes() for tiles in GROUPS)
    blob += occupancy_table().tobytes()
    text = base64.b64encode(zlib.compress(blob, 9)).decode("ascii")
    lines = [text[i:i + 10000] for i in range(0, len(text), 10000)]
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "table.txt")
    with open(path, "w", encoding="ascii", newline="\n") as handle:
        handle.write("\n".join(lines) + "\n")
    print("wrote", path, len(text), "base64 characters")


if __name__ == "__main__":
    main()
