import csv
from pathlib import Path

B = Path(__file__).resolve().parents[2] / ".out" / "bench-large"

def secs(t):
    if not t or t=="NA": return None
    p=[float(x) for x in t.split(":")]
    return p[0]*60+p[1] if len(p)==2 else p[0]*3600+p[1]*60+p[2]
runs={}
for r in csv.DictReader(open(f"{B}/runs/summary.tsv"),delimiter="\t"):
    runs[(r["ds"],int(r["n"]),r["tool"],r["seed"])]=(int(r["rc"]),secs(r["wall"]),int(r["rss_kb"]) if r["rss_kb"] else None)
sc={}
for r in csv.DictReader(open(f"{B}/runs/scores.tsv"),delimiter="\t"):
    tool,seed=r["run"].rsplit("_s",1)
    sc[(r["ds"],int(r["n"]),tool,seed)]=(int(r["parsimony"]), float(r["lnl"]))
tools=["tt_build","tt_spr","cmaple","cmaple16","iqtree"]
for ds in sorted({k[0] for k in runs}):
    ns=sorted({k[1] for k in runs if k[0]==ds})
    print(f"\n### {ds}")
    print("| N | " + " | ".join(tools) + " |")
    print("|---|" + "---|"*len(tools))
    for n in ns:
        cells=[]
        for t in tools:
            seeds=sorted({k[3] for k in runs if k[:3]==(ds,n,t)})
            if not seeds: cells.append("–"); continue
            parts=[]
            for s in seeds:
                rc,w,rss=runs[(ds,n,t,s)]
                if rc==124: parts.append(">3600s")
                elif rc!=0: parts.append(f"err({rc})")
                elif w is None or rss is None: parts.append("NA")
                else: parts.append(f"{w:.0f}s/{rss/1e6:.1f}G")
            cells.append(", ".join(parts))
        print(f"| {n} | " + " | ".join(cells) + " |")
    print(f"\n#### {ds}: parsimony / log-likelihood")
    print("| N | " + " | ".join(tools) + " |")
    print("|---|" + "---|"*len(tools))
    for n in ns:
        cells=[]
        for t in tools:
            seeds=sorted({k[3] for k in sc if k[:3]==(ds,n,t)})
            if not seeds: cells.append("–"); continue
            parts=[f"{sc[(ds,n,t,s)][0]} / {sc[(ds,n,t,s)][1]:.6g}" for s in seeds]
            cells.append("<br>".join(parts))
        print(f"| {n} | " + " | ".join(cells) + " |")
