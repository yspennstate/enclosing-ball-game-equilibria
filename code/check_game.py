"""Replay the counterexample, rational equilibria and small incidence reductions."""
from fractions import Fraction as F
from itertools import combinations, product
from math import sqrt
from random import Random
import numpy as np
from enclosing_game import exact_equilibrium, dot, difference


def check_certificate(objects, result):
    center = tuple(map(F, result["center"]))
    r2 = F(result["radius_squared"])
    assert all(dot(difference(v,center), difference(v,center)) <= r2
               for obj in objects for v in obj)
    if not result["equilibrium_exists"]:
        return
    mean = [F(0)] * len(center)
    total = F(0)
    for action in result["actions"]:
        a = F(action["probability"])
        total += a
        used = set()
        rate = F(0)
        for contact in action["contacts"]:
            i = contact["object"]
            assert i not in used
            used.add(i)
            p = tuple(map(F, contact["point"]))
            assert p in objects[i]
            delta = difference(p,center)
            assert dot(delta,delta)==r2
            s = F(contact["weight"])
            rate += s
            for coord in range(len(p)):
                mean[coord] += a*s*p[coord]
        assert rate == 1
    assert total == 1 and tuple(mean)==center


def certificates():
    segment = [(-1,), (1,)]
    pure = exact_equilibrium([segment],1)
    assert not pure["equilibrium_exists"] and pure["radius_squared"]=="1"
    mixed = exact_equilibrium([segment],2)
    check_certificate([segment],mixed)
    for x in range(-6,7):
        assert ((F(x,6)+1)+(1-F(x,6)))/2==1
    count = 0
    for n in range(2,7):
        vertices = [tuple(int(i==j) for i in range(n)) for j in range(n)]
        for copies in range(1,n+1):
            objects = [vertices]*copies
            for slots in {1,2,n}:
                result = exact_equilibrium(objects,slots)
                assert F(result["radius_squared"]) == F(n-1,n)
                assert result["equilibrium_exists"] == (copies*slots>=n)
                check_certificate(objects,result)
                count += 1
        for k in range(1,n+1):
            best = F(0)
            for subset in combinations(vertices,k):
                best = max(best, F(exact_equilibrium([list(subset)])["radius_squared"]))
            assert best/F(n-1,n)==F(n*(k-1),(n-1)*k)
    for obj in [[[(0,0)]], [[(0,0),(1,0)],[(1,0),(1,1)]], [[(-5,0),(5,0)],[(0,1)]]]:
        result = exact_equilibrium(obj)
        check_certificate(obj,result)
    print(f"Interval pure maximin 0, minimax 1. Exact certificates and budget decisions on {count} simplex instances; regular-face ratios at all sizes for 2–6 vertices.")


def covers():
    n = 6
    triples = [sum(1<<i for i in idx) for idx in combinations(range(n),3)]
    pos = neg = 0
    for family in combinations(triples,n):
        if any(sum((mask>>i)&1 for mask in family)!=3 for i in range(n)):
            continue
        exact_cover = any(i&j==0 for i,j in combinations(family,2))
        # Enclosing radius squared of two selected incidence contacts.
        score = max(F((i^j).bit_count(),4) for i,j in combinations(family,2))
        assert (score==F(3,2))==exact_cover
        if not exact_cover:
            assert score <= F(3,2)*(1-F(3,n*(n-3)))
        # At a balanced tag cycle every site must have the same weight.
        signed = [[1 if m&(1<<i) else 0 for i in range(n)] for m in family]
        def incidence_zero(signs):
            return all(sum(s*row[i] for s,row in zip(signs,signed))+1==0 for i in range(n))
        feasible = any(incidence_zero(signs) for signs in product((-1,1),repeat=n))
        assert feasible==exact_cover
        pos += exact_cover
        neg += not exact_cover
    assert min(pos,neg)>0
    print(f"All {pos+neg} restricted six-element incidence families: {pos} yes, {neg} no. Both reductions agree with exhaustive exact cover.")


def oracle():
    rng = Random(247)
    worst = 0.
    for case in range(16):
        pts = np.array([[rng.randint(-8,8) for _ in range(3)] for _ in range(8)], dtype=float)
        r2 = float(F(exact_equilibrium([[tuple(map(int,p)) for p in pts]])["radius_squared"]))
        m=40
        weights = np.zeros(len(pts))
        weights[0]=1
        best = float('inf')
        for jj,gamma in enumerate([2/(j+2) for j in range(m)]+[1/m]*m):
            mean = weights@pts
            sq = np.sum((pts-mean)**2,axis=1)
            idx = sq.argmax()
            var = weights@sq
            gap = sq[idx]-var
            if jj>=m and gap<best:
                best=gap
                cert=var/(weights@np.sqrt(sq))
                recorded=sqrt(sq[idx])-cert
                assert cert<=sqrt(r2)+1e-10
                # y-weighted sum vanishes even with repeated vertices.
                assert np.linalg.norm(weights@(mean-pts))<1e-10
            weights *= 1-gamma
            weights[idx] += gamma
            newmean=weights@pts
            newvar=weights@np.sum((pts-newmean)**2,axis=1)
            assert abs(newvar-(var+gamma*gap-gamma**2*sq[idx]))<1e-10
        assert 0<=recorded+1e-10 and recorded<=20*sqrt(r2)/m
        worst=max(worst,recorded/sqrt(r2))
    print(f"16 farthest-point replays, 1,280 variance updates; largest observed normalized primal-dual gap {worst:.7f}.")


if __name__=="__main__":
    certificates()
    covers()
    oracle()
