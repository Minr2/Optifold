import json
import sys
from itertools import product
from math import floor, dist
from statistics import mean

def read(path):
    with open(path) as file:
        data = json.load(file)
    rows = {}
    
    for entry in data["entries"]:
        letters = entry["aa"].upper()
        seq = letters.replace("-", "")

        # every 3 numbers ->  (x, y, z)
        nums = list(map(float, entry["ca"].split(",")))
        coords = []
        for i in range(0, len(nums), 3):
            coords.append(tuple(nums[i:i + 3]))

        key = (seq,  tuple(coords))
        rows[key] = letters

    original = round(100 * data["statistics"]["msaLDDT"], 6)
    return rows, data["scores"], original

def align(rows, scores, ref):
    # take out the ref -> only the partner is left
    partners = rows.keys() - {ref}
    other = partners.pop()
    coords = other[1]

    points = {}
    pct = {}
    i = j = 0
 
    # i = ref pos, j = partner pos
    for a, b, score in zip(rows[ref], rows[other], scores):
        if score >= 0:
            points[i] = coords[j]
            pct[i] = round(100 * score, 6)
        if a != "-":
            i += 1
        if b != "-":
            j += 1
    return points, pct

def avg(values):
    if not values:
        return "NA"
    return round(mean(values), 6)

def find_pairs(coords, used):
    # https://docs.lammps.org/Developer_par_neigh.html - box idea
    cutoff = 15  # box width in angstroms
    offsets = list(product((-1, 0, 1), repeat=3))  # 3x3x3 including our box
    boxes = {}
    pairs = []

    for i in used:
        x, y, z = coords[i]
        x = floor(x / cutoff)  # 31 -> box 2, -1 -> box -1
        y = floor(y / cutoff)
        z = floor(z / cutoff)

        for dx, dy, dz in offsets:
            box = (x + dx, y + dy, z + dz)
            for j in boxes.get(box, ()):
                ref_dist = dist(coords[i], coords[j])
                if 0.000001 < ref_dist <= cutoff:  # next box can still be too far
                    pairs.append((i, j, ref_dist))

        # add i last b/c only want to check points seen before
        boxes.setdefault((x, y, z), []).append(i)
    return pairs

def score(hits, neighbors):
    scores = [25 * hits[i] / neighbors[i] for i in hits if neighbors[i] > 0]
    return avg(scores)

def compare(pairs, points, common):

    hits = {i: 0 for i in points}
    neighbors = {i: 0 for i in points}
    shared_hits = {i: 0 for i in common}
    shared_neighbors = {i: 0 for i in common}

    for i, j, ref_dist in pairs:
        if i not in points or j not in points:
            continue

        change = abs(ref_dist - dist(points[i], points[j]))
        pair_hits = 0
        # https://doi.org/10.1093/bioinformatics/btt473 for  cutoffs
        for limit in [0.5, 1, 2, 4]:
            if change < limit:  # change = 2 -> only 4 passes
                pair_hits += 1

        # if B is missing G, S-G still counts for A but not for shared
        both = i in common and j in common
        for pos in (i, j):
            hits[pos] += pair_hits
            neighbors[pos] += 1
            if both:
                shared_hits[pos] += pair_hits
                shared_neighbors[pos] += 1

    return score(hits, neighbors), score(shared_hits, shared_neighbors)

def coverage(label, count, length):
    # all percentages here use the full length
    if length:
        pct = str(round(100 * count / length, 1)) + "%"
    else:
        pct = "NA"
    print(label, count, f"({pct})")

def show(label, a, b):
    if "NA" in (a, b):
        lead = "NA"
    elif a == b:
        lead = "tie"
    elif a > b:
        lead = "A"
    else:
        lead = "B"
    print(label, a, b, lead)
    return lead


def outcome(first, last):
    if "NA" in (first, last):
        return "cannot compare"
    if first == last == "tie":
        return "Tie in both"
    if "tie" in (first, last):
        return f"{first} to {last}"
    if first == last:
        return f"Same leader ({first})"
    return f"Ranking changed ({first} to {last})"

def margin(lead, a, b):
    if lead == "NA":
        return "no score available"
    if lead == "tie":
        return "Tie (0%)"

    gap = abs(a - b)
    digits = 6 if gap < 0.01 else 2
    amount = round(gap, digits)
    unit = "percentage point" if amount == 1 else "percentage points"
    return f"{lead} leads by {amount} {unit}"

path_a, path_b = sys.argv[1:]
rows_a, scores_a, original_a = read(path_a)
rows_b, scores_b, original_b = read(path_b)

# same letters and xyz in both files
refs = rows_a.keys() & rows_b.keys()
if len(refs) != 1:
    sys.exit("need exactly one shared ref")

ref = refs.pop()
seq, coords = ref

a, pct_a = align(rows_a, scores_a, ref)
b, pct_b = align(rows_b, scores_b, ref)
common = a.keys() & b.keys()  # {0, 1, 2, 3} & {0, 2, 3} -> {0, 2, 3}
pairs = find_pairs(coords, a.keys()| b.keys())  # either side, so we keep G
own_a, shared_a = compare(pairs, a, common)
own_b, shared_b = compare(pairs, b, common)

length = len(seq)
print("Optifold Coverage")
print("Reference length", length)
coverage("Scored in A", len(a), length)
coverage("Scored in B", len(b), length)
coverage("Shared positions", len(common), length)
coverage("Only in A", len(a) - len(common), length)
coverage("Only in B", len(b) - len(common), length)

print("Comparison A (%) B (%) Leads")
start = show("FoldMason original", original_a, original_b)
show("Reuse shared scores", avg([pct_a[i] for i in common]), avg([pct_b[i] for i in common]))
separate = show("Optifold separate", own_a, own_b)
end = show("Optifold shared", shared_a, shared_b)

# separate vs shared keeps the formula the same and changes which positions count
print("Original vs shared", outcome(start, end))
print("Coverage effect", outcome(separate, end))
print("Separate comparison", margin(separate, own_a, own_b))
print("Shared comparison", margin(end, shared_a, shared_b))

if {start, end} == {"A", "B"}:
    if a.keys() != b.keys() or len(scores_a) != len(scores_b):
        print("recheck on shared positions")
