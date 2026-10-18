CXX := g++
CXXFLAGS := -std=c++23 -O2 -march=native -fno-exceptions -Wall -Wextra -Wpedantic -I..
.PHONY: test
test: ../build/holieb_graph_test
	../build/holieb_graph_test
../build/holieb_graph_test: ../tests/hoLieBGraph_test.cpp ../hoLieBGraph.hpp ../hoLieBGraphStandardizer.hpp ../hqpGraphStandardizer.hpp ConnectedGenerator.hpp GraphFiles.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -fopenmp $< -o $@

V ?= 3
E ?= 3
OUT ?= 2
IN ?= 1
SAVE_TARGET := ../build/holieb_save_connected_V$(V)_E$(E)_O$(OUT)_I$(IN)
.PHONY: save-connected
save-connected: $(SAVE_TARGET)
$(SAVE_TARGET): save_connected.cpp ConnectedGenerator.hpp GraphFiles.hpp ../hoLieBGraph.hpp ../hoLieBGraphStandardizer.hpp ../hqpGraphStandardizer.hpp ../LinearProbeSet.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -fopenmp -DHOLIEB_V=$(V) -DHOLIEB_E=$(E) -DHOLIEB_OUT=$(OUT) -DHOLIEB_IN=$(IN) $< -o $@

.PHONY: tetrahedron-lift
tetrahedron-lift: ../build/holieb_tetrahedron_lift
../build/holieb_tetrahedron_lift: tetrahedron_lift.cpp ConnectedGenerator.hpp ../hoLieBGraph.hpp ../hoLieBGraphStandardizer.hpp ../hqpGraphStandardizer.hpp ../hqpGraphGeneration/Cohomology.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -fopenmp $< -o $@

COHOMOLOGY_TARGET := ../build/holieb_cohomology_V$(V)_E$(E)_O$(OUT)_I$(IN)
.PHONY: cohomology-case
cohomology-case: $(COHOMOLOGY_TARGET)
$(COHOMOLOGY_TARGET): cohomology_case.cpp ConnectedGenerator.hpp GraphFiles.hpp ../hoLieBGraph.hpp ../hoLieBGraphStandardizer.hpp ../hqpGraphStandardizer.hpp ../hqpGraphGeneration/BlockRank.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -fopenmp -DHOLIEB_V=$(V) -DHOLIEB_E=$(E) -DHOLIEB_OUT=$(OUT) -DHOLIEB_IN=$(IN) $< -o $@
