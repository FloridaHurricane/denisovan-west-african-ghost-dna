PY=/workspace/ghost-dna/catalog/followup/.venv/bin/python
export NW=3
$PY sim_length_test.py 120 pilot_350ka_1.5pct 350 0.015 0,1,2,3,4,5,6,7
$PY sim_length_test.py 120 pilot_450ka_1.5pct 450 0.015 0,1,2,3,4,5,6,7
$PY sim_length_test.py 120 pilot_550ka_1.5pct 550 0.015 0,1,2,3,4,5,6,7
$PY sim_length_test.py 120 pilot_550ka_3pct 550 0.03 0,1,2,3,4,5,6,7
