# Stage T: San+Mbuti (HGDP) haplotypes over the narrow chr10 core region, from gnomAD HGDP+1KG phased v2 (GRCh38; Koenig et al. 2024; HGDP: Bergstrom et al. 2020), via the exact-byte BCF reader (stageL2/bcfrange.py).
import sys, os, json, gzip, re
src = open("/workspace/ghost-dna/followup/stageQ/q2/fetch_Q2_san.py").read().split('if __name__ == "__main__":')[0]
src = src.replace('/workspace/ghost-dna/followup/stageQ/q2/', '/workspace/ghost-dna/followup/stageT/').replace('L.LOG = LD + "bytes_Q2_san.log"; L.LIMIT = float(os.environ.get("Q2_LIMIT", 0.42e9))', 'L.LOG = LD + "bytes_T.log"; L.LIMIT = float(os.environ.get("T_LIMIT", 0.15e9))')
assert "stageT/" in src and "bytes_T.log" in src
exec(compile(src, "fetch_Q2_san_as_T", "exec"))
import numpy as np
get("https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz", SC + "hg19ToHg38.over.chain.gz", "chain38")
meta = get("https://ngs.sanger.ac.uk/production/hgdp/hgdp_wgs.20190516/metadata/hgdp_wgs.20190516.metadata.txt", SC + "hgdp_meta.txt", "hgdp_meta")
if not os.path.exists(SC + "groups.json"):
    h21 = header("21")[0]; txt = h21[9:].split(b"\x00")[0].decode(); vs = [l for l in txt.split("\n") if l.startswith("#CHROM")][0].split("\t")[9:]; S = set(vs); pop = {}
    for l in list(open(meta))[1:]:
        t = l.rstrip("\n").split("\t"); ids = [t[0]] + ([t[1].split(".", 1)[1]] if "." in t[1] else [])
        for i in ids:
            if i in S: pop[i] = t[5]
    g = {k: sorted(s for s, p in pop.items() if p == k) for k in ("San", "Mbuti", "Biaka", "Mandenka", "Yoruba")}
    g["target"] = g["San"] + g["Mbuti"]; g["all"] = sorted(set(sum((g[k] for k in g), [])))
    json.dump(g, open(SC + "groups.json", "w")); print({k: len(v) for k, v in g.items()}, flush=True)
CH38 = {k: np.array([b[:4] for b in sorted(v)], np.int64) for k, v in chain(SC + "hg19ToHg38.over.chain.gz", True).items()}; CHPT = {}; GRP = json.load(open(SC + "groups.json"))
GRP["target"] = list(GRP["all"]); globals().update(CH38=CH38, CHPT=CHPT, GRP=GRP)
beg, end = int(sys.argv[1]), int(sys.argv[2])
print(worker(("10", beg, end, "X")), "used %.1f MB total" % (L.used() / 1e6), flush=True)
