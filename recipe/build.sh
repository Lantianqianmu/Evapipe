#!/usr/bin/env bash
set -euo pipefail
app="$PREFIX/share/evapipe"
mkdir -p "$app/data" "$app/bin" "$PREFIX/bin"
"$CXX" ${CXXFLAGS:-} -O3 -std=c++17 src/markers.cpp ${LDFLAGS:-} -lz -o "$app/bin/evapipe-kmers"
"$CXX" ${CXXFLAGS:-} -O3 -std=c++17 -shared -fPIC src/pairfit.cpp ${LDFLAGS:-} -o "$app/bin/evapipe-pairfit.so"
"$CXX" ${CXXFLAGS:-} -O3 -std=c++17 src/confirm.cpp ${LDFLAGS:-} -o "$app/bin/evapipe-confirm"
install -m644 bin/phase_graph.py bin/combination_fit.py bin/final_review.py bin/genomic_index.py bin/fragment_fit.py "$app/bin/"
install -m644 bin/evapipe_output.py bin/evapipe_reference.py bin/four_field.py "$app/bin/"
install -m755 bin/evapipe-{index,fit} "$app/bin/"
install -m644 data/cds_junctions.tsv data/introns.tsv "$app/data/"
install -m755 evapipe "$PREFIX/bin/"
