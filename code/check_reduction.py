"""Check the RXC3 reduction exactly on every 3-regular family of six triples of a six-element set.

For each family C and each k in {1, 2}, build p_S = 1_S - (3/n) 1 for S in C, take q/k copies of the
list of the p_S (q = n/3 = 2), and compare "k actions guarantee R" (exact_equilibrium with budget k)
with "C contains an exact cover". Exact rational arithmetic throughout.
"""
from fractions import Fraction as F
from itertools import combinations
from enclosing_game import exact_equilibrium

n = 6
q = n // 3
triples = list(combinations(range(n), 3))
yes = no = 0
for family in combinations(triples, n):
    if any(sum(i in S for S in family) != 3 for i in range(n)):
        continue
    cover = any(set(a).isdisjoint(b) for a, b in combinations(family, 2))
    pts = [tuple(F(int(i in S)) - F(3, n) for i in range(n)) for S in family]
    for k in (1, 2):
        objects = [pts] * (q // k)
        res = exact_equilibrium(objects, k)
        assert F(res["radius_squared"]) == 3 - F(9, n), res["radius_squared"]
        assert all(F(x) == 0 for x in res["center"])
        assert res["equilibrium_exists"] == cover, (family, k)
    yes += cover
    no += not cover
print(f"{yes + no} three-regular families of six triples on six elements: {yes} with an exact cover, {no} without;"
      f" for k = 1 and k = 2 the budget decision matches exact cover in every case.")
