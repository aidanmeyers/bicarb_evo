#!/usr/bin/env bash
# Writes results/software_versions.txt for the Methods section.
cd "$(dirname "$0")/.."
mkdir -p results
{
  echo "date: $(date -I)"
  echo "mafft: $(mafft --version 2>&1 | head -1)"
  echo "pal2nal: $(pal2nal.pl 2>&1 | grep -m1 -i 'pal2nal' )"
  echo "trimal: $(trimal --version 2>&1 | head -1)"
  echo "orthofinder: $(orthofinder -h 2>&1 | grep -m1 -i 'version')"
  echo "diamond: $(diamond version 2>&1 | head -1)"
  echo "iqtree: $( (iqtree2 --version || iqtree3 --version || iqtree --version) 2>&1 | head -1)"
  echo "hyphy: $(hyphy --version 2>&1 | head -1)"
  echo "usalign: $(USalign -h 2>&1 | grep -m1 -i 'version')"
  echo "python: $(python3 --version)"
  python3 -c "import numpy,scipy,pandas,matplotlib;print('numpy',numpy.__version__,'scipy',scipy.__version__,'pandas',pandas.__version__,'matplotlib',matplotlib.__version__)"
  echo "AlphaFold 3: AlphaFold Server (record the date you ran jobs; server reports the model version in the job JSON)"
  echo "ChimeraX: record from Help > About"
} > results/software_versions.txt
cat results/software_versions.txt
