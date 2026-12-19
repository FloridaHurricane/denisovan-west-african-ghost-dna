import json, os, urllib.request
prompt = """You are an expert in human population genetics. Public-science question only.

Has anyone in the published literature or preprints suggested or considered that the 'ghost' archaic population inferred in West African genomes (e.g., Durvasula & Sankararaman 2020 Science Advances; Lipson et al. 2020; Ragsdale et al. 2023 Nature structured-stem model; Hammer et al. 2011; Lachance et al. 2012; Hsieh et al. 2016) could be related to Denisovans, i.e., a Denisovan-side or Denisovan-like lineage (a sister branch of Denisovans) living in Africa? Or that Denisovans themselves had African-related ancestry or a deeper 'superarchaic' component (e.g., Rogers et al. 2017/2020; Prufer 2014 superarchaic in Denisovans; Mafessoni/Peyregne)? 

Please list specific papers (authors, year, journal) that discuss this, say clearly what each one actually claims, and clearly separate (a) papers that directly propose a Denisovan-related ghost in Africa, (b) papers that discuss related ideas (e.g., superarchaic ghost in Denisovans, Denisovan-like segments found in Africans, back-migration), and (c) whether the specific idea of a Denisovan-side sister lineage contributing to African ancestry appears to be new/untested. Be honest about uncertainty and say if you are not sure a citation exists. Keep it under 500 words."""
body = {"contents":[{"parts":[{"text":prompt}]}],
        "generationConfig":{"maxOutputTokens":3000,"thinkingConfig":{"thinkingBudget":512}}}
req = urllib.request.Request("https://generativelanguage.googleapis.com/v1beta/models/gemini-4-neon:generateContent",
    data=json.dumps(body).encode(), headers={"Content-Type":"application/json","x-goog-api-key":os.environ["GEMINI_API_KEY"]})
r = json.load(urllib.request.urlopen(req, timeout=180))
json.dump(r, open("neon_denisovan_ghost.json","w"), indent=1)
print("".join(p.get("text","") for p in r["candidates"][0]["content"]["parts"]))
