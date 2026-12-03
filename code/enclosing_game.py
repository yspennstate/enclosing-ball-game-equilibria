"""Exact small-instance solver for the Zheng–Tan SEB game on rational vertex lists.

Run: python3 enclosing_game.py input.json [--max-actions K]
Input: an array of nonempty objects, each an array of vertex coordinate arrays.
Coordinates may be integers, decimals, or fraction strings. Output uses exact
rational strings. A listed contact with slot probability a and conditional
weight s supplies y_i = s * (center - contact) / sqrt(radius_squared).
At radius zero use y_i = 0. Unlisted objects in a slot receive weight zero
and may use any input vertex.
"""
import argparse
from fractions import Fraction as F
from itertools import combinations
import json


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def difference(x, y):
    return tuple(a - b for a, b in zip(x, y))


def solve(matrix, rhs):
    rows = [list(row) + [value] for row, value in zip(matrix, rhs)]
    for j in range(len(rows)):
        pivot = next((i for i in range(j, len(rows)) if rows[i][j]), None)
        if pivot is None:
            return None
        rows[pivot], rows[j] = rows[j], rows[pivot]
        scale = rows[j][j]
        rows[j] = [value / scale for value in rows[j]]
        for i, row in enumerate(rows):
            if i != j and row[j]:
                rows[i] = [a - row[j] * b for a, b in zip(row, rows[j])]
    return [row[-1] for row in rows]


def candidate(points):
    edges = [difference(p, points[0]) for p in points[1:]]
    gram = [[dot(a, b) for b in edges] for a in edges]
    coeff = solve(gram, [dot(a, a) / 2 for a in edges])
    if coeff is None:
        return None
    weights = [1 - sum(coeff), *coeff]
    if min(weights) <= 0:
        return None
    center = tuple(sum(w * x for w, x in zip(weights, coord))
                   for coord in zip(*points))
    offset = difference(points[0], center)
    return center, dot(offset, offset), weights


def assign_contacts(points, owners, slots):
    assigned = {}

    def augment(j, seen):
        for owner in owners[points[j]]:
            for slot in range(slots):
                key = (owner, slot)
                if key in seen:
                    continue
                seen.add(key)
                if key not in assigned or augment(assigned[key], seen):
                    assigned[key] = j
                    return True
        return False

    if all(augment(j, set()) for j in range(len(points))):
        return assigned
    return None


def exact_equilibrium(objects, max_actions=None):
    if not objects or any(not obj for obj in objects):
        raise ValueError("Supply one or more nonempty vertex lists.")
    dim = len(objects[0][0])
    if max_actions is not None and (type(max_actions) is not int or max_actions < 1):
        raise ValueError("The action budget must be a positive integer.")
    owners = {}
    for i, obj in enumerate(objects):
        for vertex in obj:
            if len(vertex) != dim:
                raise ValueError("All vertices must have the same dimension.")
            point = tuple(F(str(x)) for x in vertex)
            indices = owners.setdefault(point, [])
            if not indices or indices[-1] != i:
                indices.append(i)
    vertices = tuple(owners)
    slots = min(max_actions or dim + 1, dim + 1)
    ball = None
    for size in range(1, min(dim + 1, len(vertices)) + 1):
        for points in combinations(vertices, size):
            result = candidate(points)
            if result is None:
                continue
            center, radius2, weights = result
            if ball is None:
                if any(dot(v, v) > radius2 for v in
                       (difference(p, center) for p in vertices)):
                    continue
                ball = center, radius2
            elif (center, radius2) != ball:
                continue
            matching = assign_contacts(points, owners, min(slots, size))
            if matching is None:
                continue
            actions = []
            for slot in sorted({key[1] for key in matching}):
                entries = sorted((i, j) for (i, h), j in matching.items() if h == slot)
                mass = sum(weights[j] for i, j in entries)
                actions.append({"probability": str(mass), "contacts": [
                    {"object": i, "point": list(map(str, points[j])),
                     "weight": str(weights[j] / mass)} for i, j in entries]})
            return {"center": list(map(str, center)), "radius_squared": str(radius2),
                    "equilibrium_exists": True, "actions": actions}
    if ball is None:
        raise ArithmeticError("No supporting ball found.")
    return {"center": list(map(str, ball[0])), "radius_squared": str(ball[1]),
            "equilibrium_exists": False, "actions": []}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="JSON file of vertex lists")
    parser.add_argument("--max-actions", type=int)
    args = parser.parse_args()
    with open(args.input) as stream:
        objects = json.load(stream, parse_float=str)
    print(json.dumps(exact_equilibrium(objects, args.max_actions), indent=2))


if __name__ == "__main__":
    main()
