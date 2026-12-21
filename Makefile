CXX      := g++
CXXFLAGS := -O3 -Wall -Wextra -fopenmp
LDFLAGS  := -lflint -lmpfr -lgmp -lm

.PHONY: all clean verify

all: kam_arb scan_orbits scan_scaled scan_high_rmin

kam_arb: kam_arb.cpp jet_arb.hpp
	$(CXX) $(CXXFLAGS) kam_arb.cpp -o kam_arb $(LDFLAGS)

scan_orbits: scan_orbits.cpp
	$(CXX) $(CXXFLAGS) scan_orbits.cpp -o scan_orbits -lm

scan_scaled: scan_scaled.cpp
	$(CXX) $(CXXFLAGS) scan_scaled.cpp -o scan_scaled -lm

scan_high_rmin: scan_high_rmin.cpp
	$(CXX) $(CXXFLAGS) scan_high_rmin.cpp -o scan_high_rmin -lm

verify: kam_arb
	bash verify_all.sh

clean:
	rm -f kam_arb scan_orbits scan_scaled scan_high_rmin
