import json, os, urllib.request
prompt = """You are an expert in human functional genomics. Public-science question only.

A 34.3-kb haplotype block at hg19 chr10:66,424,408-66,458,668 (hg38 chr10:64,664,651-64,698,911, band 10q21.2) carries an Africa-specific haplotype (~13% of African haplotypes, absent outside Africa except ~3.5% in Middle East via African gene flow) that closely matches the Altai Denisovan, with a split time from Denisovan of ~1.1-1.4 Ma. It lies in a gene desert: no RefSeq genes inside; nearest are pseudogene ANXA2P3 (~127 kb away, hg19 66.585 Mb) and lncRNA LINC02671 (~200 kb away); REEP3 and JMJD1C are roughly 1 Mb or more away (please check). One GWAS Catalog SNP inside: rs7900909, response to statin therapy, p=8e-6 (sub-threshold). Local recombination ~0.52 cM/Mb.

Questions:
1. What genes in the surrounding ~2 Mb (e.g., REEP3, JMJD1C, NRBF2, ANXA7, CTNNA3, LRRTM3, ZNF365, ADO, EGR2) could plausibly be regulated by distal enhancers here? Are there known TAD boundaries or enhancer-gene links in this region of 10q21? Be honest if unsure.
2. What do you know about rs7900909 or nearby GWAS/eQTL signals here? Be honest if unsure.
3. Give a concrete, free, open-data plan (GTEx v8/v10 eQTL & sQTL, ENCODE cCREs, Roadmap/EpiMap chromatin states, Hi-C/TAD data e.g. 4DN or 3D Genome Browser, ABC model enhancer-gene predictions, GWAS Catalog, UK Biobank/Pan-UKB PheWAS but noting this haplotype is African-specific so European biobanks will lack carriers, H3Africa / AWI-Gen / Uganda Genome Resource GWAS, PAGE study) to test whether this haplotype does anything. Rank steps by value per effort.
4. What is the most likely honest prior: functional or neutral leftover?
Under 450 words, plain English where possible."""
body = {"contents":[{"parts":[{"text":prompt}]}],
        "generationConfig":{"maxOutputTokens":3000,"thinkingConfig":{"thinkingBudget":512}}}
req = urllib.request.Request("https://generativelanguage.googleapis.com/v1beta/models/gemini-4-neon:generateContent",
    data=json.dumps(body).encode(), headers={"Content-Type":"application/json","x-goog-api-key":os.environ["GEMINI_API_KEY"]})
r = json.load(urllib.request.urlopen(req, timeout=180))
json.dump(r, open("neon_chr10_function.json","w"), indent=1)
print("".join(p.get("text","") for p in r["candidates"][0]["content"]["parts"]))
