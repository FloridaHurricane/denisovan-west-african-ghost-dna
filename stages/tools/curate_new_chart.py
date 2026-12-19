#!/usr/bin/env python3
"""Curate a new chart for this repository using Google AI Studio (gemini-4-neon).

Reads GEMINI_API_KEY from the environment (never prints it), sends a single
text-only science-only prompt describing the new chart alongside the existing
CHARTS.md catalog, and prints the JSON decision:
  - category: MAIN | SUPPORTING | OUTDATED
  - reason: one-line rationale
  - caption: plain-English one-line caption (for MAIN)
  - supersedes: list of existing chart filenames superseded by this new chart

Usage:
  python3 tools/curate_new_chart.py \
      --file stageZ9_example.png \
      --description "Age comparison across 360 random windows at chr10 block D." \
      [--stage "Stage Z9"] \
      [--charts-md CHARTS.md] \
      [--dry-run]
"""

import argparse
import json
import os
import pathlib
import sys
import urllib.error
import urllib.request

API_URL = "https://generativelanguage.googleapis.com/v1beta/models/gemini-4-neon:generateContent"

PROJECT_SUMMARY = (
    "Exploratory open-data tests of untested hypotheses on West African ghost DNA "
    "and a Denisovan-matching 34.3-kb haplotype on chromosome 10 (block D: hg19 "
    "chr10:66,424,408-66,458,668; ~13% of African copies, 0% outside Africa; closest "
    "match Altai Denisovan). Genome-wide count found ~0-25 similar stretches, fitting "
    "ancient leftover/ILS (~5-30) rather than a 1% ghost-cousin mixing event (200-800). "
    "Ordinary African version is Population A; D + Denisovan sit on a ~4-5 Ma branch; "
    "no genes inside; KCNIP4 is a Neanderthal-matching mirror image. Everything is an "
    "untested hypothesis."
)


def load_existing_charts(charts_md_path: pathlib.Path) -> str:
    if not charts_md_path.exists():
        return "(No existing CHARTS.md found.)"
    lines = []
    for line in charts_md_path.read_text(encoding="utf-8").splitlines():
        if line.startswith("## ") or line.startswith("| [") or line.startswith("| `"):
            lines.append(line)
    return "\n".join(lines)


def build_payload(filename: str, description: str, stage: str, existing_catalog: str) -> dict:
    prompt = f"""You are a careful population-genetics reviewer curating figures for a public GitHub repository.
All results are exploratory and labelled as untested hypotheses.

Project summary:
{PROJECT_SUMMARY}

Existing curated charts (from CHARTS.md):
{existing_catalog}

New chart to evaluate:
- Filename: {filename}
- Stage: {stage or "unspecified"}
- Description: {description}

Classify this new chart into exactly one category:
- "MAIN": tells the core story for a reader or reviewer
- "SUPPORTING": useful methods, validation control, or secondary context
- "OUTDATED": redundant, superseded, or likely to confuse a reader (do not add)

Also identify whether this new chart supersedes any existing MAIN or SUPPORTING chart(s) listed above.

Return ONLY valid JSON:
{{
  "file": "{filename}",
  "category": "MAIN|SUPPORTING|OUTDATED",
  "reason": "concise one-line reason (<= 22 words)",
  "caption": "plain-English one-line caption if MAIN, else empty string",
  "supersedes": ["existing_chart.png"]
}}
"""
    return {
        "contents": [{"parts": [{"text": prompt}]}],
        "generationConfig": {
            "maxOutputTokens": 3000,
            "thinkingConfig": {"thinkingBudget": 512},
            "responseMimeType": "application/json",
        },
    }


def call_gemini(payload: dict, api_key: str) -> dict:
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        API_URL,
        data=data,
        headers={
            "Content-Type": "application/json",
            "x-goog-api-key": api_key,
        },
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=90) as resp:
        raw = json.loads(resp.read().decode("utf-8"))
    parts = raw.get("candidates", [{}])[0].get("content", {}).get("parts", [])
    text = ""
    for p in parts:
        if isinstance(p.get("text"), str) and not p.get("thought"):
            text += p["text"]
    return json.loads(text)


def main() -> int:
    parser = argparse.ArgumentParser(description="Ask Gemini (gemini-4-neon) to curate a new chart.")
    parser.add_argument("--file", required=True, help="New chart filename (e.g. stageZ9_age.png)")
    parser.add_argument("--description", required=True, help="One-to-two-sentence description of what the chart shows")
    parser.add_argument("--stage", default="", help="Optional stage label (e.g. Stage Z9)")
    parser.add_argument(
        "--charts-md",
        default=str(pathlib.Path(__file__).resolve().parent.parent / "CHARTS.md"),
        help="Path to CHARTS.md (default: repo root CHARTS.md)",
    )
    parser.add_argument("--dry-run", action="store_true", help="Build and validate the request without calling Gemini")
    args = parser.parse_args()

    existing = load_existing_charts(pathlib.Path(args.charts_md))
    payload = build_payload(args.file, args.description, args.stage, existing)

    if args.dry_run:
        print(json.dumps({
            "dry_run": True,
            "endpoint": API_URL,
            "file": args.file,
            "prompt_chars": len(payload["contents"][0]["parts"][0]["text"]),
            "generationConfig": payload["generationConfig"],
        }, indent=2))
        return 0

    api_key = os.environ.get("GEMINI_API_KEY", "").strip()
    if not api_key:
        print("Error: GEMINI_API_KEY environment variable is not set.", file=sys.stderr)
        return 2

    try:
        decision = call_gemini(payload, api_key)
    except urllib.error.HTTPError as e:
        print(f"HTTP error {e.code} calling Gemini API.", file=sys.stderr)
        return 1
    except Exception as e:
        print(f"Error calling Gemini API: {e}", file=sys.stderr)
        return 1

    print(json.dumps(decision, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
