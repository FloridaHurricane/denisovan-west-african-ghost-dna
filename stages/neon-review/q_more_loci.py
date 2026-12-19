import json, os, urllib.request
prompt = """You are an expert in human population genetics and archaic admixture. Public-science question only.

Context (untested hypothesis): We found a 34-kb Africa-specific haplotype at hg19 chr10:66.42-66.46 Mb (~13% of African haplotypes, absent outside Africa) that nearly matches the Altai Denisovan, yet splits from it ~1.1-1.4 Ma (older than the Papuan Denisovan blocks, which split ~215-348 ka). Other African-only Denisovan-like blocks we already know of: chr1:153.5, chr2:140.0, chr2:213.5, chr9:118.1, chr10:120.7 Mb (hg19); plus a deep non-archaic African block at chr11:127.7 Mb (matches neither Neanderthal nor Denisovan) and random-window hit chr2:194.4 Mb. A genome-wide scan is running.

Please suggest:
1. Specific published genomic regions (with gene names and approximate hg19/hg38 coordinates if you know them; say clearly if unsure) that are known or proposed to carry deeply divergent African-specific haplotypes, possible archaic/ghost introgression in Africans, or archaic haplotypes shared between Africans and Denisovans/Neanderthals. Examples to consider: MUC7 (Xu et al. 2017), HLA, APOL1 region, the Hammer 2011 loci, Lachance 2012 loci, Hsieh 2016 structural variants, Plagnol & Wall 2006, Lorente-Galdos 2019, Durvasula 2020 top segments (e.g., near genes involved in tumor suppression / hormone signaling they mentioned), Ragsdale 2023 deep lineages, chromosome 4 region near ... etc. Only list ones you are reasonably confident exist; mark confidence high/medium/low.
2. The best search strategies to find more 'breakthrough-style' stretches using free open data (1000G, HGDP, SGDP, Altai/Vindija/Chagyrskaya/Denisova genomes, ancient African genomes), e.g. which signal combinations are most diagnostic of real deep ghost ancestry vs luck, and which would be genuinely surprising (e.g., African-only blocks closer to Neanderthal than Denisovan; blocks matching neither archaic with very old splits; blocks found in ancient southern African foragers but missing in modern West Africans).
3. Top 5 regions you'd test first and why.
Under 600 words. Be honest about uncertainty; do not invent coordinates."""
body = {"contents":[{"parts":[{"text":prompt}]}],
        "generationConfig":{"maxOutputTokens":4000,"thinkingConfig":{"thinkingBudget":512}}}
req = urllib.request.Request("https://generativelanguage.googleapis.com/v1beta/models/gemini-4-neon:generateContent",
    data=json.dumps(body).encode(), headers={"Content-Type":"application/json","x-goog-api-key":os.environ["GEMINI_API_KEY"]})
r = json.load(urllib.request.urlopen(req, timeout=180))
json.dump(r, open("neon_more_loci.json","w"), indent=1)
c=r["candidates"][0]; print(c.get("finishReason")); print("".join(p.get("text","") for p in c["content"]["parts"]))
