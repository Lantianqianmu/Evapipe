CXX ?= c++
CXXFLAGS ?= -O3
.PHONY: all test
all: bin/evapipe-confirm bin/evapipe-kmers bin/evapipe-pairfit.so

bin/evapipe-kmers: src/markers.cpp src/genomic.hpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $< $(LDFLAGS) -lz -o $@

bin/evapipe-pairfit.so: src/pairfit.cpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 -shared -fPIC $< $(LDFLAGS) -o $@

test: all
	python3 -m unittest discover -s tests

bin/evapipe-confirm: src/confirm.cpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $< $(LDFLAGS) -o $@
