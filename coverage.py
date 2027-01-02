import argparse
import csv
import json
import re
import shlex

from html import escape
from itertools import product
from math import dist, floor, isfinite
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory

__version__ = "0.1.0"

def read(path):
    with open(path, encoding="utf-8") as file:
        data = json.load(file)

    # https://github.com/steineggerlab/foldmason/blob/4-dd3c235/src/strucclustutils/msa2lddt.cpp#L609-L646
    entries = data["entries"]
    scores = data["scores"]
    stats = data["statistics"]
    if not isinstance(entries, list) or len(entries) != 2:
        raise ValueError("use a FoldMason report with exactly two structures")
    if not isinstance(scores, list) or not scores:
        raise ValueError("missing FoldMason column scores")

    rows = {}
    for entry in entries:
        letters = entry["aa"].upper()
        if len(letters) != len(scores) or not re.fullmatch("[A-Z-]+", letters):
            raise ValueError("check the alignment columns")
        seq = letters.replace("-", "")

        # A-GST -> 5 columns but only 4 sets of xyz
        nums = list(map(float, entry["ca"].split(",")))
        if not seq or len(nums) != 3 * len(seq) or not all(map(isfinite, nums)):
            raise ValueError("need one set of C-alpha coordinates per residue")

        coords = []
        for i in range(0, len(nums), 3):
            coords.append(tuple(nums[i:i + 3]))

        if len(set(coords)) != len(coords):
            raise ValueError("repeated C-alpha coordinates")
        key = (seq, tuple(coords))
        rows[key] = letters

    if len(rows) != 2:
        raise ValueError("both structures in this report are identical")

    original = stats["msaLDDT"]
    if type(original) not in (int, float) or not 0 <= original <= 1:
        raise ValueError("check the FoldMason score")
    for value in scores:
        if type(value) not in (int, float) or not (value == -1 or 0 <= value <= 1):
            raise ValueError("check the FoldMason column scores")

    # -1 contributes 0, but the column still counts in FoldMason's default mean
    total = sum(max(value, 0) for value in scores)
    if abs(original - total / len(scores)) > 0.00002:
        raise ValueError("use FoldMason's original all-column score")

    return rows, scores, round(100 * original, 6), stats.get("cmdString")


def alignment_settings(command):
    # Galaxy can change the thread count and paths for each run.
    runtime = argparse.ArgumentParser(add_help=False, allow_abbrev=False, exit_on_error=False)
    runtime.add_argument("--threads", "-v", "--guide-tree", "--report-mode", "--gpu", nargs="?")
    try:
        return runtime.parse_known_args(shlex.split(command))[1]
    except (ValueError, argparse.ArgumentError):
        return command


def align(rows, scores, ref):
    # take out the ref -> only the partner is left
    partners = rows.keys() - {ref}
    other = partners.pop()
    coords = other[1]

    points = {}
    pct = {}
    positions = {}
    i = j = 0

    # i = ref pos, j = partner pos. col counts gaps too
    columns = zip(rows[ref], rows[other], scores, strict=True)
    for col, (a, b, score) in enumerate(columns, 1):
        if a == b == "-" or ("-" in (a, b) and score >= 0):
            raise ValueError("check the gaps in the report")
        # A -1 can still have two aligned residues. Keep their coordinates.
        if a != "-" and b != "-":
            points[i] = coords[j]
        if score >= 0:
            pct[i] = round(100 * score, 6)
        if a != "-":
            positions[i] = (col, j + 1 if b != "-" else "NA")
            i += 1
        if b != "-":
            j += 1
    return points, pct, positions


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


def position_scores(hits, neighbors):
    return {i: 25 * hits[i] / neighbors[i] for i in hits if neighbors[i] > 0}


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
        # https://doi.org/10.1093/bioinformatics/btt473 for cutoffs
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

    # keep each position for the TSV and round after averaging
    own = position_scores(hits, neighbors)
    shared = position_scores(shared_hits, shared_neighbors)
    return avg(own.values()), avg(shared.values()), shared, shared_neighbors


def coverage(label, count, length):
    # all percentages here use the full length
    if length:
        pct = str(round(100 * count / length, 1)) + "%"
    else:
        pct = "NA"
    return f"{label} {count} ({pct})"

def leader(a, b):
    if "NA" in (a, b):
        lead = "NA"
    elif a == b:
        lead = "tie"
    elif a > b:
        lead = "A"
    else:
        lead = "B"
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


def write_html(path, overview, rows, results, shared_count, length, used):
    # one line per result, same numbers as in terminal
    with open(path, "w", encoding="utf-8") as file:
        print('<!doctype html><html lang="en"><meta charset="utf-8">', file=file)
        print('<title>Optifold Coverage</title><body>', file=file)
        print("<p>Optifold Coverage</p>", file=file)
        print("<p>" + "<br>".join(map(escape, overview)) + "</p>", file=file)
        print(f"<p>{shared_count} of {length} positions shared, {used} with shared neighbors</p>", file=file)
        print('<table><tr><th>Comparison</th><th>A (%)</th><th>B (%)</th><th>Leads</th></tr>', file=file)
        for row in rows:
            cells = "".join("<td>" + escape(str(value)) + "</td>" for value in row)
            print("<tr>" + cells + "</tr>", file=file)
        print("</table>", file=file)
        print("<p>" + "<br>".join(map(escape, results)) + "</p>", file=file)
        print("</body></html>", file=file)


def write_positions(path, seq, pos_a, pos_b, pct_a, pct_b, local_a, local_b, counts):
    with open(path, "w", encoding="utf-8", newline="") as file:
        out = csv.writer(file, delimiter="\t", lineterminator="\n")
        header = "ref_pos aa a_col b_col a_pos b_pos a_fm_pct b_fm_pct"
        out.writerow((header + " neighbors a_shared_pct b_shared_pct").split())

        for i, letter in enumerate(seq):
            col_a, a = pos_a[i]
            col_b, b = pos_b[i]
            row = [i + 1, letter, col_a, col_b, a, b]
            row += [pct_a.get(i, "NA"), pct_b.get(i, "NA"), counts.get(i, 0)]
            if counts.get(i, 0):
                row += [round(local_a[i], 6), round(local_b[i], 6)]
            else:
                row += ["NA", "NA"]
            out.writerow(row)


def run(path_a, path_b, folder=None):
    rows_a, scores_a, original_a, settings_a = read(path_a)
    rows_b, scores_b, original_b, settings_b = read(path_b)

    # Galaxy can rename files so match the seq and xyz instead
    refs = rows_a.keys() & rows_b.keys()
    if len(refs) != 1:
        raise ValueError("need exactly one structure in common")

    ref = refs.pop()
    seq, coords = ref
    a, pct_a, pos_a = align(rows_a, scores_a, ref)
    b, pct_b, pos_b = align(rows_b, scores_b, ref)
    common = a.keys() & b.keys()
    pairs = find_pairs(coords, a.keys() | b.keys())  # either side, so we keep G
    own_a, shared_a, local_a, counts = compare(pairs, a, common)
    own_b, shared_b, local_b, _ = compare(pairs, b, common)

    length = len(seq)
    overview = [
        f"Reference length      {length}",
        coverage("Scored in A          ", len(pct_a), length),
        coverage("Scored in B          ", len(pct_b), length),
        coverage("Shared positions     ", len(common), length),
        coverage("Only in A            ", len(a) - len(common), length),
        coverage("Only in B            ", len(b) - len(common), length),
    ]

    # Reuse only the scores FoldMason reported at shared positions.
    reported_a = [pct_a[i] for i in common if i in pct_a]
    reported_b = [pct_b[i] for i in common if i in pct_b]
    if len(reported_a) != len(common) or len(reported_b) != len(common):
        overview.append(f"Scores reused at shared positions: A {len(reported_a)}, B {len(reported_b)}")
    reuse_a = avg(reported_a)
    reuse_b = avg(reported_b)
    start = leader(original_a, original_b)
    separate = leader(own_a, own_b)
    end = leader(shared_a, shared_b)
    rows = [
        ("FoldMason original", original_a, original_b, start),
        ("Reuse shared scores", reuse_a, reuse_b, leader(reuse_a, reuse_b)),
        ("Optifold separate", own_a, own_b, separate),
        ("Optifold shared", shared_a, shared_b, end),
    ]

    # separate vs shared keeps the formula the same and changes which positions count
    results = [
        "Original vs shared    " + outcome(start, end),
        "Coverage effect       " + outcome(separate, end),
        "Separate comparison   " + margin(separate, own_a, own_b),
        "Shared comparison     " + margin(end, shared_a, shared_b),
    ]
    if {start, end} == {"A", "B"}:
        if a.keys() != b.keys() or len(scores_a) != len(scores_b):
            results.append("recheck on shared positions")

    if settings_a != settings_b:
        if not settings_a or not settings_b:
            results.append("Warning: FoldMason settings are missing from one report.")
        elif alignment_settings(settings_a) != alignment_settings(settings_b):
            results.append("Warning: FoldMason settings differ between A and B.")

    if folder is None:
        print("Optifold Coverage")
        for line in overview:
            print(line)
        print()
        print("Comparison            A (%)       B (%)       Leads")
        for label, first, second, lead in rows:
            print(label.ljust(21), str(first).ljust(11), str(second).ljust(11), lead)
        print()
        for line in results:
            print(line)
        return

    # Keep the terminal spacing out of the Galaxy report.
    overview = [" ".join(line.split()) for line in overview]
    results = [" ".join(line.split()) for line in results]
    if folder.exists() or folder.is_symlink():
        raise ValueError("pick a new output folder")
    folder.parent.mkdir(parents=True, exist_ok=True)

    # finish both files before giving them to Galaxy
    with TemporaryDirectory(dir=folder.parent) as temp:
        out = Path(temp) / "results"
        out.mkdir()
        write_html(out / "report.html", overview, rows, results, len(common), length, len(local_a))
        write_positions(out / "positions.tsv", seq, pos_a, pos_b, pct_a, pct_b, local_a, local_b, counts)
        out.rename(folder)

def main():
    parser = argparse.ArgumentParser(description="Compare two pairwise FoldMason JSON reports.")
    parser.add_argument("path_a", type=Path, help="report A")
    parser.add_argument("path_b", type=Path, help="report B with the same reference")
    parser.add_argument("--out-dir", type=Path, help="write report.html and positions.tsv to a new folder")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    args = parser.parse_args()

    try:
        run(args.path_a, args.path_b, args.out_dir)
    except (KeyError, TypeError, AttributeError, OverflowError, RecursionError):
        parser.error("expected two FoldMason structure reports in JSON format")
    except (OSError, ValueError) as error:
        parser.error(str(error))



if __name__ == "__main__":
    main()
