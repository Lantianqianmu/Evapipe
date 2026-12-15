CXX ?= c++
CXXFLAGS ?= -O3
.PHONY: all test
all: bin/evapipe-kmers bin/evapipe-joint.so

bin/evapipe-kmers: src/markers.cpp src/genomic.hpp src/dense.hpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $< $(LDFLAGS) -lz -o $@

bin/evapipe-joint.so: src/signatures.cpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 -shared -fPIC $< $(LDFLAGS) -o $@

bin/evapipe-pairfit.so: src/pairfit.cpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 -shared -fPIC $< $(LDFLAGS) -o $@

test: all bin/evapipe-confirm bin/evapipe-pairfit.so
	python3 -m unittest discover -s tests

bin/evapipe-confirm: src/confirm.cpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $< $(LDFLAGS) -o $@
