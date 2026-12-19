#!/bin/bash
cd /workspace/ghost-dna/catalog/followup6
export PYTHONDONTWRITEBYTECODE=1 NW=1
P=../followup/.venv/bin/python
$P rescore_gc.py pyrho_yri cousins2025_structured_split1.5Ma_merge290ka_80_20 600 pyrho_yri_gcfull 5.9e-8 100
echo RUN1DONE
$P rescore_gc.py pyrho_yri ragsdale_merger_with_stem_migration 600 pyrho_yri_gchalf 3.0e-8 100
echo RUN2DONE
$P rescore_gc.py pyrho_yri ragsdale_merger_with_stem_migration 600 pyrho_yri_gcquarter 1.5e-8 100
echo RUN3DONE
echo ALLDONE
