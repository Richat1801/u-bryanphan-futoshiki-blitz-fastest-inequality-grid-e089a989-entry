# Futoshiki Blitz: Fastest Inequality Grid Solver

![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)
![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Richat1801/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989-entry/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Richat1801/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989-entry/reward.svg)

Entry for the make.fun bounty
[Futoshiki Blitz: Fastest Inequality Grid Solver](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989):
solve batches of Futoshiki puzzles (N×N Latin grids with inequality
clues, N = 4..8, up to 32 puzzles per batch) in the least total CPU
time. Python 3.13, standard library only, deterministic, no network.

## Algorithm

- Every cell keeps a **bitmask domain** of its still-possible values.
- A **work queue** propagates each domain shrinkage: a singleton value
  is removed from its row and column, and each inequality `a < b`
  trims `a` below `b`'s largest remaining value and `b` above `a`'s
  smallest remaining value, so bounds travel through empty cells
  along inequality chains.
- When the queue drains, the rows/columns that changed are swept for
  **hidden singles** (a value that fits in only one cell of the unit,
  found with `once`/`twice` bit tricks) and for values with no home
  left; forced cells re-enter the queue.
- Search branches on the open cell with the **fewest remaining values
  (MRV)**, ties broken by inequality degree, copying the small domain
  list per guess.
- Value ordering is heavy-tailed on these puzzles, so search runs
  under a **node budget with restarts**: extremes-first, ascending,
  least-constraining, inequality-direction, then seeded shuffles
  (seed derived from the puzzle, so output is deterministic), with
  budgets growing until one attempt is unlimited. This caps the cost
  of an unlucky ordering at a few hundred nodes instead of tens of
  thousands.

## Run

Grading mode: reads the single `.in` file in `$MAKEFUN_INPUT_DIR`
(fallback `/input`) and writes the matching `.out` file in
`$MAKEFUN_OUTPUT_DIR` (fallback `/output`).

```sh
python3 -P -s main.py
```

Local sample mode (no input directory): reads stdin, writes stdout.

```sh
printf '1\n4 6\n0 0 0 0\n3 0 0 0\n4 0 0 0\n0 0 0 0\n0 0 0 1\n0 1 0 2\n0 2 0 3\n1 2 1 3\n2 3 2 2\n3 1 3 0\n' | python3 main.py
# 1 2 3 4
# 3 4 1 2
# 4 3 2 1
# 2 1 4 3
```

Input format: line 1 is `T` (1..32). Each puzzle starts with `N K`,
then N lines of N integers (0 = empty, 1..N = given), then K lines
`r1 c1 r2 c2` (0-based) meaning `grid[r1][c1] < grid[r2][c2]`.
Output: each solved grid as N lines of space-separated integers, in
input order.

## License

MIT — see [LICENSE](LICENSE).
