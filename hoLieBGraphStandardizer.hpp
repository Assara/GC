#pragma once
#include "hqpGraphStandardizer.hpp"

// Shared directed refinement/individualization engine. No edge reversal.
// Symmetric inputs and outputs are independent, unsigned permutation orbits.
template<class Graph, bool SymmetricHairs = true>
using hoLieBGraphStandardizer = hqpGraphStandardizer<Graph, SymmetricHairs>;
