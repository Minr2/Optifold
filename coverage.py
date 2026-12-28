import json
import sys
from math import dist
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

def score(coords, points, used):
    scores = []
    for i in used:
        hits = 0
        neighbors = 0

        for j in used:
            ref_dist = dist(coords[i], coords[j])
            if ref_dist <= 0.000001 or ref_dist > 15:
                continue
    
            neighbors += 1
            change = abs(ref_dist - dist(points[i], points[j]))

            # change = 2 -> only the last check passes
            for limit in [0.5, 1, 2, 4]:
                if change < limit:
                    hits += 1
        # 4 checks per neighbor.. 25 points each
        if neighbors:
            scores.append(25 * hits / neighbors)
    return avg(scores)

def show(label, a, b):
    if "NA" in (a, b):
        lead = "NA"
    elif a == b:
        lead = "tie"
    elif a > b:
        lead = "A"
    else:
        lead = "B"
    print(label, a,b, lead,sep=",")
    return lead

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

print(len(common), "of", len(seq), "shared positions")
print("check ,  A (%),B (%) , leads")

start = show("Foldmason", original_a, original_b)
show("reuse shared scores", avg([pct_a[i] for i in common]), avg([pct_b[i] for i in common]))
show("optifold separate", score(coords, a, a.keys()), score(coords, b, b.keys()))
end = show("optifold shared", score(coords, a, common), score(coords, b, common))

if {start, end} == {"A", "B"}:
    if a.keys() != b.keys() or len(scores_a) != len(scores_b):
        print("recheck on shared positions")

