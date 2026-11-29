import sys, os, csv, json, math
from collections import defaultdict, deque

MAKS_SNAP = 100  

def hav(a, b, c, d):
    r = math.pi / 180; p = math.sin((c - a) * r / 2) ** 2 + math.cos(a * r) * math.cos(c * r) * math.sin((d - b) * r / 2) ** 2
    return 6371000.0 * 2 * math.atan2(math.sqrt(p), math.sqrt(1 - p))


def baca(path):
    nodes, ways = {}, []
    if path.lower().endswith(".json"):
        for e in json.load(open(path, encoding="utf-8"))["elements"]:
            if e["type"] == "node": nodes[e["id"]] = (e["lat"], e["lon"], e.get("tags", {}))
            elif e["type"] == "way": ways.append((e["nodes"], e.get("tags", {})))
    else:
        import xml.etree.ElementTree as ET
        for e in ET.parse(path).getroot():
            tg = {t.get("k"): t.get("v") for t in e.findall("tag")}
            if e.tag == "node": nodes[int(e.get("id"))] = (float(e.get("lat")), float(e.get("lon")), tg)
            elif e.tag == "way": ways.append(([int(n.get("ref")) for n in e.findall("nd")], tg))
    return nodes, ways


nodes, ways = baca(sys.argv[1])
ways = [(nl, tg) for nl, tg in ways if len(nl) >= 2 and all(n in nodes for n in nl)]
stops = [(n, v) for n, v in nodes.items() if v[2].get("highway") == "bus_stop"]
waynodes = {n for nl, _ in ways for n in nl}


# halte -> simpul jalan terdekat (dipaksa jadi simpul graf)
halte = {}
for sid, (la, lo, tg) in stops:
    best = min(waynodes, key=lambda n: hav(la, lo, nodes[n][0], nodes[n][1]))
    if hav(la, lo, nodes[best][0], nodes[best][1]) <= MAKS_SNAP and best not in halte:
        halte[best] = tg.get("name", "(tanpa nama)").replace(",", " ")


# simpul kunci = ujung ruas, persimpangan (dipakai >=2 way), dan halte
use = defaultdict(int)
for nl, _ in ways:
    for n in nl: use[n] += 1
kunci = set(halte) | {n for n, c in use.items() if c >= 2} | {nl[0] for nl, _ in ways} | {nl[-1] for nl, _ in ways}


best = {}   # (a,b) -> (panjang, tipe); jika ganda ambil terpendek
for nl, tg in ways:
    a, L = nl[0], 0.0
    for p, q in zip(nl, nl[1:]):
        L += hav(nodes[p][0], nodes[p][1], nodes[q][0], nodes[q][1])
        if q in kunci:
            if a != q:
                k = (min(a, q), max(a, q))
                if k not in best or L < best[k][0]: best[k] = (L, tg.get("highway", "unknown"))
            a, L = q, 0.0


# komponen terbesar
g = defaultdict(list)
for (a, b) in best: g[a].append(b); g[b].append(a)
seen, comp = set(), []
for s in g:
    if s in seen: continue
    c, q = [], deque([s]); seen.add(s)
    while q:
        u = q.popleft(); c.append(u)
        for w in g[u]:
            if w not in seen: seen.add(w); q.append(w)
    comp.append(c)
besar = set(max(comp, key=len))
idx = {n: i for i, n in enumerate(sorted(besar))}


os.makedirs("data", exist_ok=True)
with open("data/nodes.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(["id", "lat", "lon", "halte", "nama"])
    for n, i in idx.items(): w.writerow([i, nodes[n][0], nodes[n][1], int(n in halte), halte.get(n, "")])
m = 0
with open("data/edges.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(["a", "b", "panjang_m", "tipe"])
    for (a, b), (L, t) in best.items():
        if a in idx and b in idx: w.writerow([idx[a], idx[b], round(L, 2), t]); m += 1
print(f"Simpul: {len(idx)} | Ruas: {m} | Halte: {sum(1 for n in idx if n in halte)} (dari {len(stops)} halte di data)")
