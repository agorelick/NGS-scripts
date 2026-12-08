#!/usr/bin/env python3
"""Split exome targets into N chunks of ~equal target bp, cutting only between
(non-overlapping) target intervals and never across chromosomes.
Output CSV rows: chr,start(1-based),end,region  (same format as the 50Mb chunk file).
Usage: python3 make_equal_target_chunks.py targets.bed old_chunks.csv N out.csv
(old_chunks.csv only supplies the chromosome list/order.)
Used to make xgen-exome-hyb-panel-v2-targets-hg38_200equalchunks.csv (N=200) from the xGen v2 hg38 targets
and the old _50Mbchunks.csv; the pipelines read that file from the lab reference_data dir.
"""
import sys
from collections import OrderedDict

bed, old_chunks, n_target, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]

# chromosome order / set taken from the existing chunk file
chroms = list(OrderedDict.fromkeys(l.split(',')[0] for l in open(old_chunks) if l.strip()))

ivs = {c: [] for c in chroms}
for l in open(bed):
    f = l.split('\t')
    if f[0] in ivs:
        ivs[f[0]].append((int(f[1]), int(f[2])))

# merge overlapping/abutting intervals so cuts never fall inside a target
merged = {}
for c in chroms:
    m = []
    for s, e in sorted(ivs[c]):
        if m and s <= m[-1][1]:
            m[-1][1] = max(m[-1][1], e)
        else:
            m.append([s, e])
    merged[c] = m
bp = {c: sum(e - s for s, e in merged[c]) for c in chroms}
total = sum(bp.values())

def alloc(size):
    return {c: max(1, round(bp[c] / size)) for c in chroms if bp[c] > 0}

# find a chunk size that gives exactly n_target chunks (allocation per chromosome)
lo, hi = total / (n_target * 4), total
for _ in range(200):
    mid = (lo + hi) / 2
    k = sum(alloc(mid).values())
    if k > n_target:
        lo = mid
    elif k < n_target:
        hi = mid
    else:
        break
k_per = alloc(mid)

rows = []
for c in chroms:
    if c not in k_per:
        continue
    k, iv = k_per[c], merged[c]
    per = bp[c] / k
    acc, start_i, made = 0, 0, 0
    for i, (s, e) in enumerate(iv):
        acc += e - s
        last = i == len(iv) - 1
        if last or (made < k - 1 and acc >= per * (made + 1)):
            rows.append((c, iv[start_i][0] + 1, iv[i][1]))
            start_i, made = i + 1, made + 1

with open(out, 'w') as fh:
    for c, s, e in rows:
        fh.write(f"{c},{s},{e},{c}_{s}_{e}\n")

sizes = sorted(sum(min(e, ce) - max(s, cs - 1) for s, e in merged[c] if s < ce and e > cs - 1)
               for c, cs, ce in rows)
print(f"chunk size target ~{mid:.0f} bp; chunks={len(rows)}; total target bp={total}; "
      f"covered={sum(sizes)}; min={sizes[0]} median={sizes[len(sizes)//2]} max={sizes[-1]}")
