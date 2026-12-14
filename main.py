#!/usr/bin/env python3
"""Exact shortest-path solver for make.fun's 64-Maze Blitz.

Reads a batch of mazes from /input/<id>.in (the only file in /input) and
writes one answer per maze to /output/<id>.out. Standard input is closed
and standard output is not read by the grader, so the file paths are the
interface. When /input does not exist (local runs), stdin/stdout are used
instead.

Input format: first line T (1..64). Each maze begins with "R C"
(2 <= R, C <= 120), followed by R lines of C characters: '.' open,
'#' wall, 'S' start, 'E' exit, exactly one S and one E per maze.
Output: one line per maze, the minimum number of 4-directional steps
from S to E, or -1 when E is unreachable.

Method: breadth-first search that switches representation with the
frontier width, because neither form wins everywhere. Measured on
synthetic batches of about 250,000 cells (the hidden-test cap), a pure
bit-parallel search took 170 ms on serpentine corridors and 93 ms on
perfect mazes but only 14 ms on open grids, while a per-cell search
showed the opposite pattern.

Wide frontier: bit-parallel BFS. A maze's open cells become the set
bits of one Python integer, laid out row by row with one wall bit of
padding after each row, so a step left or right can never wrap into
the neighbouring row. Expanding a whole frontier one layer is then
four shifts, three ORs and one AND on that integer, all done in C,
however many cells the frontier holds. The open-cell mask is built
without a per-cell Python loop: rows are joined with a '0' separator,
translated to '0'/'1' bytes ('#' -> '0', every other cell -> '1') and
parsed as a binary integer, which lays the grid out rotated half a
turn -- harmless, since steps are symmetric.

Narrow frontier: when the frontier stays at a few cells for twelve
layers running (a corridor), the search converts to a per-cell BFS
over a padded bytearray, where a layer costs in proportion to the
frontier instead of the whole grid. If that frontier later widens to
24 cells (a room), it converts back. Conversions are whole-grid but
run in C (binary formatting / parsing and byte translation), so they
cost far less than the layers they save. The narrow threshold scales
with grid area, since a bit-parallel layer gets cheaper on smaller
grids. The first layer that reaches E gives the exact distance; an
empty frontier means unreachable. Standard library only.
"""

import os
import sys

# '#' (35) and the row separator '0' (48) become '0'; every other byte
# that can appear in a grid row ('.', 'S', 'E') becomes '1'.
_TABLE = bytes(48 if i in (35, 48) else 49 for i in range(256))
# Binary digit bytes to cell bytes and back, for representation switches:
# '0' -> 0, '1' -> 1; and blocked byte 0 -> '1' (available), 1 -> '0'.
_TO_CELL = bytes(0 if i == 48 else 1 if i == 49 else i for i in range(256))
_FROM_CELL = bytes(49 if i == 0 else 48 if i == 1 else i for i in range(256))


def _solve_maze(rows, r_count, c_count):
    """Exact S->E step count for one maze, or -1. rows: list of bytes."""
    joined = b"0".join(rows)
    total = len(joined)
    stride = c_count + 1
    open_cells = int(joined.translate(_TABLE), 2)
    # Bit position of a cell: the binary parse puts the first joined
    # character at the most significant bit, so joined index j is bit
    # (total - 1 - j). Joined index of (row, col) is
    # row * (c_count + 1) + col, the +1 being the separator.
    top = total - 1
    frontier = 1 << (top - joined.index(83))  # 'S'
    target_bit = top - joined.index(69)  # 'E'
    target = 1 << target_bit
    # Cells still available to enter: open and not yet visited. The
    # start cell is removed so the search never steps back onto it.
    avail = open_cells ^ frontier
    dist = 0
    # A frontier of at most this many cells, sustained, is cheaper to
    # walk cell by cell than to expand as a whole-grid integer.
    narrow = max(1, (r_count * c_count) // 3600)
    streak = 0
    skip = 0  # layers to run before re-measuring a wide frontier
    while True:
        # Bit-parallel phase.
        while frontier:
            dist += 1
            frontier = (
                (frontier << 1)
                | (frontier >> 1)
                | (frontier << stride)
                | (frontier >> stride)
            ) & avail
            if frontier & target:
                return dist
            if not frontier:
                return -1
            avail ^= frontier
            if skip:
                skip -= 1
            else:
                width = frontier.bit_count()
                if width <= narrow:
                    streak += 1
                    if streak >= 12:
                        break
                elif width > 32:
                    # Wide: do not pay to measure every layer.
                    streak = 0
                    skip = 31
                else:
                    streak = 0
        else:
            return -1
        # Convert to per-cell form. Blocked = visited or wall = the
        # complement of avail; formatting it as binary digits gives
        # one byte per joined index, in joined order. One padding row
        # of blocked bytes at each end keeps neighbour indices in
        # range; the separator column is already blocked.
        blocked_bits = ((1 << total) - 1) ^ avail
        interior = format(blocked_bits, "0%db" % total).encode().translate(_TO_CELL)
        blocked = bytearray(b"\x01" * stride + interior + b"\x01" * stride)
        e_pos = stride + (top - target_bit)
        front = []
        bits = frontier
        while bits:
            low = bits & -bits
            front.append(stride + (top - (low.bit_length() - 1)))
            bits ^= low
        # Per-cell phase, one BFS layer per list.
        widened = False
        while front:
            if len(front) >= 24:
                widened = True
                break
            dist += 1
            nxt = []
            append = nxt.append
            for pos in front:
                nb = pos - 1
                if not blocked[nb]:
                    if nb == e_pos:
                        return dist
                    blocked[nb] = 1
                    append(nb)
                nb = pos + 1
                if not blocked[nb]:
                    if nb == e_pos:
                        return dist
                    blocked[nb] = 1
                    append(nb)
                nb = pos - stride
                if not blocked[nb]:
                    if nb == e_pos:
                        return dist
                    blocked[nb] = 1
                    append(nb)
                nb = pos + stride
                if not blocked[nb]:
                    if nb == e_pos:
                        return dist
                    blocked[nb] = 1
                    append(nb)
            front = nxt
        if not widened:
            return -1
        # Convert back: available cells are the unblocked interior,
        # and the frontier list becomes a bitmask again.
        avail = int(bytes(blocked[stride : stride + total]).translate(_FROM_CELL), 2)
        marks = bytearray(b"0" * total)
        for pos in front:
            marks[pos - stride] = 49  # '1'
        frontier = int(marks, 2)
        streak = 0
        skip = 0


def solve(data):
    tokens = data.split()
    if not tokens:
        return ""
    t = int(tokens[0])
    idx = 1
    answers = []
    for _ in range(t):
        r_count = int(tokens[idx])
        c_count = int(tokens[idx + 1])
        idx += 2
        rows = tokens[idx : idx + r_count]
        idx += r_count
        answers.append(str(_solve_maze(rows, r_count, c_count)))
    return "\n".join(answers) + "\n"


def main():
    in_path = None
    out_path = None
    if os.path.isdir("/input"):
        ins = sorted(f for f in os.listdir("/input") if f.endswith(".in"))
        if ins:
            name = ins[0]
            in_path = os.path.join("/input", name)
            base = name[:-3]
            os.makedirs("/output", exist_ok=True)
            out_path = os.path.join("/output", base + ".out")
    if in_path is not None:
        with open(in_path, "rb") as f:
            data = f.read()
        result = solve(data)
        with open(out_path, "w") as f:
            f.write(result)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.write(solve(data))


if __name__ == "__main__":
    main()
