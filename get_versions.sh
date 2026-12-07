#!/bin/bash
v() { echo "== $1"; shift; "$@" 2>&1 | grep -v '^\s*$' | head -n 3; echo; }
v OrthoFinder  orthofinder -h
v DIAMOND      diamond version
v FAMSA        famsa -h
v FastTree     FastTree -expert
v MAFFT        mafft --version
v PAL2NAL      pal2nal.pl
v trimAl       trimal --version
v IQ-TREE      iqtree2 --version
v IQ-TREE_alt  iqtree --version
v HyPhy        hyphy --version
v US-align     USalign -h
v Python       python --version
python - <<'PY'
import importlib
for m in ["numpy","scipy","pandas","matplotlib","Bio"]:
    try: print(m, importlib.import_module(m).__version__)
    except Exception as e: print(m, "not found")
PY
