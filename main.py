"""Futoshiki Blitz solver.

Reads a batch of Futoshiki puzzles from the single .in file in
$MAKEFUN_INPUT_DIR (fallback /input) and writes the solved grids to the
matching .out file in $MAKEFUN_OUTPUT_DIR (fallback /output).  With no
input directory present it reads stdin and writes stdout, so the public
sample command works by hand.

Method: every cell keeps a bitmask of its still-possible values.
A work queue propagates each shrinkage: a singleton value is removed
from its row and column, and each inequality a < b trims a below b's
largest remaining value and b above a's smallest remaining value
(so bounds travel through empty cells along inequality chains).
When the queue drains, the rows and columns that changed since the
last sweep are checked for hidden singles (a value that fits in only
one cell of the unit) and for values with no home left; any forced
cell re-enters the queue.  Search branches on the open cell with the
fewest remaining values (MRV, ties broken by inequality degree);
each guess copies the small domain list.  Value ordering is
heavy-tailed on these puzzles -- an order that solves one grid in
dozens of nodes can wander for tens of thousands on another -- so
search runs under a node budget and restarts with a different value
order (extremes-first, ascending, least-constraining, inequality
direction, then seeded shuffles) whenever the budget runs out,
with budgets growing until one attempt is unlimited.  The seed is
derived from the puzzle, so runs are deterministic.
"""

import os
import sys

# Per grid size N: (peers, units, cell_units).  peers[i] = cells sharing
# a row or column with cell i; units = the 2N rows then columns as index
# tuples; cell_units[i] = the (row, column) unit indices of cell i.
_LAYOUT = {}


class _Restart(Exception):
    """Raised when a search attempt exhausts its node budget."""


def layout(n):
    got = _LAYOUT.get(n)
    if got is None:
        peers = []
        cell_units = []
        for r in range(n):
            for c in range(n):
                ps = [r * n + cc for cc in range(n) if cc != c]
                ps += [rr * n + c for rr in range(n) if rr != r]
                peers.append(tuple(ps))
                cell_units.append((r, n + c))
        units = [tuple(r * n + c for c in range(n)) for r in range(n)]
        units += [tuple(r * n + c for r in range(n)) for c in range(n)]
        got = (tuple(peers), tuple(units), tuple(cell_units))
        _LAYOUT[n] = got
    return got


def solve(n, givens, less, greater):
    """Return the solved grid as a list of N*N values, or None.

    givens: list of N*N ints (0 = empty).  less[i]: cells that must be
    smaller than i.  greater[i]: cells that must be larger than i.
    """
    peers, units, cell_units = layout(n)
    full = (1 << n) - 1
    nn = n * n
    dom0 = [full] * nn
    for i, v in enumerate(givens):
        if v:
            dom0[i] = 1 << (v - 1)
    degree = [len(less[i]) + len(greater[i]) for i in range(nn)]
    # Deterministic seed for restart shuffles, from the puzzle itself.
    seed = 1469598103934665603
    for i, v in enumerate(givens):
        seed = ((seed ^ (v + degree[i] * 9)) * 1099511628211) & 0xFFFFFFFFFFFF
    # Restart state, reset per attempt: [mode, node budget, nodes used,
    # LCG state, MRV jitter list or None].
    attempt = [0, 0, 0, seed, None]

    def propagate(dom, stack):
        # Drain the queue of cells whose domain shrank, then sweep the
        # changed rows/columns for hidden singles; repeat until
        # stable.  Return False on a contradiction.
        queued = bytearray(nn)
        for i in stack:
            queued[i] = 1
        dirty = bytearray(2 * n)
        dirty_units = []
        while True:
            while stack:
                i = stack.pop()
                queued[i] = 0
                # This cell changed, so its row/column need a sweep.
                for u in cell_units[i]:
                    if not dirty[u]:
                        dirty[u] = 1
                        dirty_units.append(u)
                m = dom[i]
                if not m:
                    return False
                if m & (m - 1) == 0:
                    # Singleton: its value leaves the row and column.
                    keep = ~m
                    for p in peers[i]:
                        pm = dom[p]
                        if pm & m:
                            pm &= keep
                            if not pm:
                                return False
                            dom[p] = pm
                            if not queued[p]:
                                queued[p] = 1
                                stack.append(p)
                # Inequality bounds through this cell.
                lo = (m & -m).bit_length()  # smallest remaining value
                if lo > 1:
                    # Cells larger than i must exceed lo.
                    keep = full ^ ((1 << lo) - 1)
                    for j in greater[i]:
                        jm = dom[j]
                        nm = jm & keep
                        if nm != jm:
                            if not nm:
                                return False
                            dom[j] = nm
                            if not queued[j]:
                                queued[j] = 1
                                stack.append(j)
                hi = m.bit_length()  # largest remaining value
                if hi < n:
                    # Cells smaller than i must stay below hi.
                    keep = (1 << (hi - 1)) - 1
                    for j in less[i]:
                        jm = dom[j]
                        nm = jm & keep
                        if nm != jm:
                            if not nm:
                                return False
                            dom[j] = nm
                            if not queued[j]:
                                queued[j] = 1
                                stack.append(j)
            if not dirty_units:
                return True
            # Hidden singles in the changed units: a value that fits
            # in exactly one cell forces that cell; a value that fits
            # nowhere is a contradiction.  `once` holds values seen in
            # the unit, `twice` values seen in two or more cells.
            while dirty_units:
                u = dirty_units.pop()
                dirty[u] = 0
                unit = units[u]
                once = 0
                twice = 0
                for i in unit:
                    m = dom[i]
                    twice |= once & m
                    once |= m
                if once != full:
                    return False
                singles = once & ~twice
                while singles:
                    bit = singles & -singles
                    singles ^= bit
                    for i in unit:
                        if dom[i] & bit:
                            if dom[i] != bit:
                                dom[i] = bit
                                if not queued[i]:
                                    queued[i] = 1
                                    stack.append(i)
                            break
                    else:
                        return False

    def search(dom, stack):
        attempt[2] += 1
        if attempt[2] > attempt[1]:
            raise _Restart
        if not propagate(dom, stack):
            return None
        # Branch on the open cell with the fewest values (MRV);
        # ties go to the cell in the most inequalities.  Degree is
        # under 128, so one integer key orders both criteria; shuffle
        # attempts add a small per-cell jitter to the tie-break.
        jitter = attempt[4]
        best = -1
        best_key = 1 << 30
        for i, m in enumerate(dom):
            cnt = m.bit_count()
            if cnt > 1:
                key = (cnt << 7) - degree[i]
                if jitter is not None:
                    key += jitter[i]
                if key < best_key:
                    best_key = key
                    best = i
        if best < 0:
            return dom
        m = dom[best]
        bits = []
        while m:
            bit = m & -m
            m ^= bit
            bits.append(bit)
        mode = attempt[0]
        if mode == 0:
            # Extremes-first: largest, smallest, next largest, ...
            # Inequality chains pin cells toward an end of their
            # range, so an extreme guess is likelier to be right
            # and, when wrong, contradicts sooner.
            order = []
            lo_i = 0
            hi_i = len(bits) - 1
            while lo_i <= hi_i:
                order.append(bits[hi_i])
                hi_i -= 1
                if lo_i <= hi_i:
                    order.append(bits[lo_i])
                    lo_i += 1
            bits = order
        elif mode == 2:
            # Least-constraining: values fewest peers can still take.
            if len(bits) > 1:
                cnt = dict.fromkeys(bits, 0)
                for p in peers[best]:
                    pm = dom[p]
                    for bit in bits:
                        if pm & bit:
                            cnt[bit] += 1
                bits.sort(key=cnt.__getitem__)
        elif mode == 3:
            # Toward the end the inequalities push this cell: a cell
            # that must exceed neighbours tries large values first.
            if len(less[best]) > len(greater[best]):
                bits.reverse()
        elif mode >= 4:
            # Seeded shuffle (LCG; deterministic across runs).
            state = attempt[3]
            for i in range(len(bits) - 1, 0, -1):
                state = (state * 6364136223846793005
                         + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
                j = (state >> 33) % (i + 1)
                bits[i], bits[j] = bits[j], bits[i]
            attempt[3] = state
        # Mode 1 is plain ascending order.
        for bit in bits:
            child = dom[:]
            child[best] = bit
            got = search(child, [best])
            if got is not None:
                return got
        return None

    # Attempts: (value-order mode, node budget).  Most puzzles finish
    # in the first attempt; the rest restart before a bad order can
    # wander.  The last attempt is unlimited, so search is complete.
    solved = None
    schedule = [(0, 320), (1, 320), (2, 320), (3, 640),
                (4, 640), (5, 1280), (6, 2560), (0, 1 << 30)]
    for round_no, (mode, budget) in enumerate(schedule):
        attempt[0] = mode
        attempt[1] = budget
        attempt[2] = 0
        attempt[3] = seed + round_no * 0x9E3779B97F4A7C15
        if mode >= 4:
            state = attempt[3]
            jitter = []
            for _ in range(nn):
                state = (state * 6364136223846793005
                         + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
                jitter.append((state >> 40) & 15)
            attempt[4] = jitter
        else:
            attempt[4] = None
        try:
            solved = search(dom0[:], list(range(nn)))
        except _Restart:
            continue
        break
    if solved is None:
        return None
    # A singleton mask 1 << (v-1) has bit_length v.
    return [m.bit_length() for m in solved]


def run(data):
    """Solve one batch (bytes) and return the output text."""
    nums = list(map(int, data.split()))
    pos = 0
    t = nums[pos]
    pos += 1
    out = []
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        nn = n * n
        givens = nums[pos:pos + nn]
        pos += nn
        less = [[] for _ in range(nn)]
        greater = [[] for _ in range(nn)]
        for _ in range(k):
            a = nums[pos] * n + nums[pos + 1]
            b = nums[pos + 2] * n + nums[pos + 3]
            pos += 4
            greater[a].append(b)
            less[b].append(a)
        grid = solve(n, givens, less, greater)
        for r in range(n):
            out.append(" ".join(map(str, grid[r * n:(r + 1) * n])))
    return "\n".join(out) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    except OSError:
        names = []
    if names:
        os.makedirs(out_dir, exist_ok=True)
        for name in names:
            with open(os.path.join(in_dir, name), "rb") as fh:
                data = fh.read()
            text = run(data)
            out_name = name[:-3] + ".out"
            with open(os.path.join(out_dir, out_name), "w") as fh:
                fh.write(text)
    else:
        sys.stdout.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
