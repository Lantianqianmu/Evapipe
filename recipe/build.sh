#!/usr/bin/env bash
set -euo pipefail
app="$PREFIX/share/evapipe"
mkdir -p "$app/bin" "$PREFIX/bin"
"$CXX" ${CXXFLAGS:-} -O3 -std=c++17 src/markers.cpp ${LDFLAGS:-} -lz -o "$app/bin/evapipe-kmers"
"$CXX" ${CXXFLAGS:-} -O3 -std=c++17 -shared -fPIC src/signatures.cpp ${LDFLAGS:-} -o "$app/bin/evapipe-joint.so"
install -m644 bin/joint_fit.py "$app/bin/"
install -m644 bin/phase_graph.py bin/linkage.py bin/genomic_index.py "$app/bin/"
install -m644 bin/annotations.py bin/evapipe_output.py bin/evapipe_reference.py bin/four_field.py "$app/bin/"
install -m755 bin/evapipe-{index,fit} "$app/bin/"
install -m755 evapipe "$PREFIX/bin/"
