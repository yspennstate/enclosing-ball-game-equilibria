# Equilibria of the smallest enclosing ball game

Yitzchak Shmalo, December 2026. Zenodo: https://doi.org/10.5281/zenodo.24796753

Zheng and Tan wrote the smallest ball enclosing compact convex sets K_1, ..., K_N in R^d as the value of a zero-sum
game between a player who picks a centre and a player who picks a point and a direction in each set, and asked for
algorithms that find its equilibria. A saddle point in pure strategies need not exist. The paper shows that the best
guarantee of a mixture of at most k actions is the largest circumradius of a list taking at most k points from each
set. So d+1 actions always suffice, and a pure saddle point exists exactly when the centre is a convex combination of
contact points in distinct sets. For 2 <= k <= d+1 the worst ratio of the k-action guarantee to the radius is
sqrt((d+1)(k-1)/(dk)), by Henk's generalization of Jung's theorem. Deciding whether k actions suffice is NP-complete for each fixed k, while an optimal mixture
is found by convex quadratic programming, and a farthest-point iteration gives epsilon-equilibria after O(1/epsilon)
queries.

## Files

- `paper/main.tex`, `paper/main.pdf`: the paper.
- `code/enclosing_game.py`: decides in exact rational arithmetic whether k actions guarantee the radius, for
  polytopes given by short vertex lists, and returns the mixture when one exists.
  Run: `python3 code/enclosing_game.py input.json --max-actions K`.
- `code/check_game.py`: the interval example, the regular-simplex ratios for two to six vertices, sixteen
  floating-point runs of the farthest-point iteration, and two further exact-cover reductions not used in the paper.
- `code/check_reduction.py`: the reduction of Theorem 5.1 on all 330 three-regular families of six triples on six
  elements (300 have an exact cover); for k = 1 and k = 2 the answer matches exact cover in every case.
- `CREDITS.md`: the results this work uses and where.
- `SHA256SUMS`: checksums of the files above.

The programs need Python 3.10 or later (`check_game.py` also needs NumPy). Run them from the `code` folder:

```
cd code
python3 check_reduction.py
python3 check_game.py
```
