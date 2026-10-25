CXX := g++
CXXFLAGS := -std=c++23 -O3 -march=native -fno-exceptions -Wall -Wextra -Wpedantic -Wno-unknown-pragmas -I..
IO ?= 2
TADPOLES ?= 2
TARGET := ../build/hqp_tadpole_splits_$(IO)_$(TADPOLES)
TREE_TARGET := ../build/hqp_trees_$(IO)
V ?= 3
TOTAL ?= 6
DIM_TARGET := ../build/hqp_dimensions_$(V)_$(TOTAL)
WEIGHT ?= 3
COH_TARGET := ../build/hqp_cohomology_w$(WEIGHT)
SURVEY_TARGET := ../build/hqp_cohomology_tree_gluing_w$(WEIGHT)
LOOP ?= 8
COH_CASE_TARGET := ../build/hqp_cohomology_L$(LOOP)_V$(V)
COH_ARITY_TARGET := ../build/hqp_cohomology_arities_T$(TOTAL)_V$(V)
LAST_VERTEX ?= 8
FIXED_TARGET := ../build/hqp_cohomology_IO$(IO)_w$(WEIGHT)_Vmax$(LAST_VERTEX)
DISTANCE_TARGET := ../build/hqp_distance_cohomology_w$(WEIGHT)

.PHONY: distance-cohomology test-distance
distance-cohomology: $(DISTANCE_TARGET)

$(DISTANCE_TARGET): distance_cohomology.cpp DistanceFiltration.hpp LoopGenerator.hpp GraphFiles.hpp BlockRank.hpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -fopenmp -DHQP_WEIGHT=$(WEIGHT) $< -o $@

../build/hqp_distance_filtration_test: ../tests/hqp_distance_filtration_test.cpp DistanceFiltration.hpp LoopGenerator.hpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) $< -o $@

test-distance: ../build/hqp_distance_filtration_test
	../build/hqp_distance_filtration_test

.PHONY: cohomology-fixed-arity
cohomology-fixed-arity: $(FIXED_TARGET)

$(FIXED_TARGET): cohomology.cpp LoopGenerator.hpp ../LinearProbeSet.hpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp ../VectorSpace/sparse_rank.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -DHQP_FIXED_IO=$(IO) -DHQP_SURVEY_WEIGHT=$(WEIGHT) -DHQP_LAST_VERTEX=$(LAST_VERTEX) $< -o $@

.PHONY: all run test trees run-trees dimensions run-dimensions cohomology run-cohomology
all: $(TARGET)

cohomology: $(COH_TARGET)

.PHONY: cohomology-survey
cohomology-survey: $(SURVEY_TARGET)

$(SURVEY_TARGET): cohomology.cpp HairGluing.hpp TreeGenerator.hpp LoopGenerator.hpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp ../VectorSpace/sparse_rank.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -DHQP_SURVEY_WEIGHT=$(WEIGHT) $< -o $@

.PHONY: cohomology-case cohomology-arities
cohomology-case: $(COH_CASE_TARGET)

cohomology-arities: $(COH_ARITY_TARGET)

$(COH_ARITY_TARGET): cohomology.cpp LoopGenerator.hpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp ../VectorSpace/sparse_rank.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -DHQP_ARITY_TOTAL=$(TOTAL) -DHQP_TARGET_VERTICES=$(V) $< -o $@

$(COH_CASE_TARGET): cohomology.cpp LoopGenerator.hpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -DHQP_TARGET_LOOP=$(LOOP) -DHQP_TARGET_VERTICES=$(V) $< -o $@

run-cohomology: $(COH_TARGET)
	$(COH_TARGET)

$(COH_TARGET): cohomology.cpp HairGluing.hpp TreeGenerator.hpp LoopGenerator.hpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp ../VectorSpace/sparse_rank.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -DHQP_MAX_WEIGHT=$(WEIGHT) $< -o $@

$(TARGET): tadpole_splits.cpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -DHQP_IO=$(IO) -DHQP_TADPOLES=$(TADPOLES) $< -o $@

run: $(TARGET)
	$(TARGET)

trees: $(TREE_TARGET)

run-trees: $(TREE_TARGET)
	$(TREE_TARGET) $(ARGS)

dimensions: $(DIM_TARGET)

run-dimensions: $(DIM_TARGET)
	$(DIM_TARGET)

$(DIM_TARGET): dimensions.cpp HairGluing.hpp TreeGenerator.hpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -DHQP_VERTICES=$(V) -DHQP_TOTAL=$(TOTAL) $< -o $@

$(TREE_TARGET): trees.cpp TreeGenerator.hpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -DHQP_IO=$(IO) $< -o $@

test: ../build/hqp_tadpole_splits_test ../build/hqp_trees_test ../build/hqp_gluing_test
	../build/hqp_tadpole_splits_test
	../build/hqp_trees_test
	../build/hqp_gluing_test

../build/hqp_gluing_test: gluing_test.cpp HairGluing.hpp TreeGenerator.hpp LoopGenerator.hpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) $< -o $@

../build/hqp_trees_test: trees_test.cpp TreeGenerator.hpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) $< -o $@

../build/hqp_tadpole_splits_test: tadpole_splits_test.cpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) $< -o $@

DISCONNECTED_TARGET := ../build/hqp_disconnected_V$(V)_T$(TOTAL)
.PHONY: disconnected test-disconnected
disconnected: $(DISCONNECTED_TARGET)

$(DISCONNECTED_TARGET): disconnected.cpp DisconnectedGenerator.hpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp ../LinearProbeSet.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -fopenmp -DHQP_VERTICES=$(V) -DHQP_TOTAL=$(TOTAL) $< -o $@

test-disconnected: ../build/hqp_disconnected_test
	../build/hqp_disconnected_test

../build/hqp_disconnected_test: disconnected_test.cpp DisconnectedGenerator.hpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp ../LinearProbeSet.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -fopenmp $< -o $@

INVARIANT_COH_TARGET := ../build/hqp_connected_cohomology_w$(WEIGHT)
.PHONY: invariant-cohomology
invariant-cohomology: $(INVARIANT_COH_TARGET)

$(INVARIANT_COH_TARGET): invariant_cohomology.cpp Cohomology.hpp ConnectedGenerator.hpp InvariantHairGluing.hpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp ../VectorSpace/sparse_rank.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -fopenmp -DHQP_WEIGHT=$(WEIGHT) $< -o $@

$(COH_TARGET) $(SURVEY_TARGET) $(COH_CASE_TARGET) $(COH_ARITY_TARGET) $(FIXED_TARGET): Cohomology.hpp

CONNECTED_TARGET := ../build/hqp_connected_V$(V)_T$(TOTAL)
.PHONY: connected test-connected
connected: $(CONNECTED_TARGET)

$(CONNECTED_TARGET): connected.cpp ConnectedGenerator.hpp InvariantHairGluing.hpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp ../LinearProbeSet.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -fopenmp -DHQP_VERTICES=$(V) -DHQP_TOTAL=$(TOTAL) $< -o $@

test-connected: ../build/hqp_connected_test
	../build/hqp_connected_test

../build/hqp_connected_test: connected_test.cpp ConnectedGenerator.hpp DisconnectedGenerator.hpp InvariantHairGluing.hpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -fopenmp $< -o $@

$(DISCONNECTED_TARGET) ../build/hqp_disconnected_test: InvariantHairGluing.hpp

INVARIANT_CASE_TARGET := ../build/hqp_connected_cohomology_w$(WEIGHT)_V$(V)
.PHONY: invariant-cohomology-case
invariant-cohomology-case: $(INVARIANT_CASE_TARGET)

$(INVARIANT_CASE_TARGET): invariant_cohomology.cpp Cohomology.hpp ConnectedGenerator.hpp InvariantHairGluing.hpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp ../VectorSpace/sparse_rank.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -fopenmp -DHQP_WEIGHT=$(WEIGHT) -DHQP_TARGET_VERTEX=$(V) $< -o $@

$(INVARIANT_COH_TARGET) $(INVARIANT_CASE_TARGET): BlockRank.hpp ../VectorSpace/block_wiedemann.hpp

.PHONY: test-block-rank
test-block-rank: ../build/hqp_block_rank_test
	../build/hqp_block_rank_test

../build/hqp_block_rank_test: block_rank_test.cpp BlockRank.hpp Cohomology.hpp ../VectorSpace/block_wiedemann.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -fopenmp $< -o $@

SAVE_CONNECTED_TARGET := ../build/hqp_save_connected_V$(V)_T$(TOTAL)
.PHONY: save-connected test-graph-files
save-connected: $(SAVE_CONNECTED_TARGET)

$(SAVE_CONNECTED_TARGET): save_connected.cpp GraphFiles.hpp ConnectedGenerator.hpp InvariantHairGluing.hpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp ../IO/Serialization.hpp ../IO/File.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -fopenmp -DHQP_VERTICES=$(V) -DHQP_TOTAL=$(TOTAL) $< -o $@

test-graph-files: ../build/hqp_graph_files_test
	../build/hqp_graph_files_test

../build/hqp_graph_files_test: graph_files_test.cpp GraphFiles.hpp ConnectedGenerator.hpp InvariantHairGluing.hpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -fopenmp $< -o $@

FILE_CASE_TARGET := ../build/hqp_file_cohomology_w$(WEIGHT)_V$(V)_IO$(IO)
.PHONY: file-cohomology-case
file-cohomology-case: $(FILE_CASE_TARGET)

$(FILE_CASE_TARGET): invariant_cohomology.cpp Cohomology.hpp BlockRank.hpp GraphFiles.hpp ../hqpGraph.hpp ../hqpGraphStandardizer.hpp ../VectorSpace/block_wiedemann.hpp
	@mkdir -p ../build
	$(CXX) $(CXXFLAGS) -fopenmp -DHQP_WEIGHT=$(WEIGHT) -DHQP_TARGET_VERTEX=$(V) -DHQP_FILE_IO=$(IO) $< -o $@
