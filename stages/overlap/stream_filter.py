import sys, tarfile, csv, gzip, os, io, time
out = "/workspace/ghost-dna/overlap/trace_filtered"
os.makedirs(out, exist_ok=True)
keep = ["chromosome","start","end","length(bp)","mean_posterior","assign_label","samplename","ID"]
csv.field_size_limit(1<<30)
t0=time.time()
tf = tarfile.open(fileobj=sys.stdin.buffer, mode="r|gz")
n=0
for m in tf:
    n+=1
    if m.isfile() and "/tables/" in "/"+m.name and not os.path.basename(m.name).startswith("._") and (m.name.endswith(".csv") or m.name.endswith(".csv.gz")):
        print("MEMBER", m.name, m.size, flush=True)
    else:
        continue
    base=os.path.basename(m.name).replace(".csv.gz","").replace(".csv","")
    raw = tf.extractfile(m)
    if m.name.endswith(".gz"):
        raw = gzip.GzipFile(fileobj=raw)
    f = io.TextIOWrapper(raw, encoding="utf8", newline="")
    r = csv.reader(f)
    hdr = next(r)
    print("HEADER", base, hdr, flush=True)
    idx = [hdr.index(c) for c in keep if c in hdr]
    cols=[hdr[i] for i in idx]
    rows=0
    with gzip.open(os.path.join(out, base+".tsv.gz"), "wt") as o:
        o.write("\t".join(cols)+"\n")
        for row in r:
            o.write("\t".join(row[i] for i in idx)+"\n"); rows+=1
    print("DONE", base, rows, round(time.time()-t0), "s", flush=True)
print("ALLDONE members", n, round(time.time()-t0), flush=True)
