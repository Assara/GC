#pragma once

#include <algorithm>
#include <array>
#include <memory>
#include <vector>

#include "GraphDirections.hpp"
#include "GraphIsomorphism.hpp"
#include "GraphStandardizer.hpp"
#include "VectorSpace/LinComb.hpp"

template <typename GraphType>
class OCGraph : public VectorSpace::LinComb<GraphDirections<GraphType>, fieldType> {
	public:
		using DirectionType = GraphDirections<GraphType>;
		using DirectionComb = VectorSpace::LinComb<DirectionType, fieldType>;
		using Basis = BasisElement<OCGraph, fieldType>;
		using Element = BasisElement<DirectionType, fieldType>;
		using SplitGraphType = typename GraphType::SplitGraph;
		using SplitOCGraphType = OCGraph<SplitGraphType>;
		using SplitLinComb = VectorSpace::LinComb<SplitOCGraphType, fieldType>;
		using IsoType = GraphIsomorphism<GraphType::N_VERTICES_, GraphType::N_EDGES_>;
		using AutomorphismList = std::vector<IsoType>;
		using Automorphisms = std::shared_ptr<const AutomorphismList>;
		using Standardizer = GraphStandardizer<
			GraphType::N_VERTICES_,
			GraphType::N_EDGES_,
			GraphType::N_OUT_HAIR_,
			GraphType::N_IN_HAIR_,
			GraphType::C_,
			GraphType::D_,
			fieldType
		>;

		OCGraph() = default;

		explicit OCGraph(const GraphType& input_graph)
			: graph(input_graph) {}

		explicit OCGraph(GraphType input_graph, DirectionComb input_directions, Automorphisms input_automorphisms = {})
			: DirectionComb(std::move(input_directions)),
			  graph(std::move(input_graph)),
			  automorphisms(std::move(input_automorphisms)) {}

		template<class Stream>
		static void serialize_header(Stream& io) {
			gc_io::header(io, "OCGraph", {1});
			GraphType::serialize_header(io);
			DirectionComb::serialize_header(io);
		}
		void serialize_raw(gc_io::output& out) const {
			graph.serialize_raw(out);
			DirectionComb::serialize_raw(out);
		}
		static OCGraph deserialize_raw(gc_io::input& in) {
			auto graph = GraphType::deserialize_raw(in);
			auto directions = DirectionComb::deserialize_raw(in);
			// Automorphisms are a cache, reconstructed when standardizing.
			return OCGraph(std::move(graph), std::move(directions));
		}

		signedInt compare(const OCGraph& other) const {
			return graph.compare(other.graph);
		}

		bool operator<(const OCGraph& other) const {
			return compare(other) < 0;
		}

		bool operator==(const OCGraph& other) const {
			return compare(other) == 0;
		}

		static Basis merge(Basis a, Basis b) {
			DirectionComb merged = static_cast<const DirectionComb&>(a.getValue()) * a.getCoefficient();
			merged += static_cast<const DirectionComb&>(b.getValue()) * b.getCoefficient();

			OCGraph merged_graph(
				a.getValue().graph,
				std::move(merged),
				a.getValue().automorphisms ? a.getValue().automorphisms : b.getValue().automorphisms
			);

			const fieldType outer_coeff = merged_graph.size() == 0 ? fieldType{0} : fieldType{1};
			return Basis(std::move(merged_graph), outer_coeff);
		}

		OCGraph delta_e() const {
			OCGraph result(graph, DirectionComb{}, automorphisms);

			for (const Element& elem : this->raw_elements()) {
				std::array<Int, GraphType::N_VERTICES_> true_counts{};
				for (Int i = 0; i < GraphType::SIZE; ++i) {
					if (elem.getValue()[i]) {
						++true_counts[graph.half_edges[i]];
					}
				}

				fieldType sign = fieldType{1};
				for (Int offset = 0; offset < GraphType::SIZE; ++offset) {
					const Int i = GraphType::SIZE - 1 - offset;
					if (!elem.getValue()[i]) {
						continue;
					}
					if (true_counts[graph.half_edges[i]] <= 1) {
						sign = -sign;
						continue;
					}

					DirectionType next = elem.getValue();
					next[i] = false;
					result.append_in_basis_order(next, elem.getCoefficient() * sign);
					sign = -sign;
				}
			}

			if (!result.automorphisms) {
				result.sort_elements();
			} else {
				result.standardize_directions_without_vertex_check();
				result.sort_elements();
			}
			return result;
		}

		SplitLinComb delta_v() const {
			SplitLinComb result;
			const auto graph_splits = graph.unsorted_full_splits(fieldType{1});
			result.reserve(graph_splits.size());

			for (const auto& split_be : graph_splits.raw_elements()) {
				typename SplitOCGraphType::DirectionComb lifted_directions;

				for (const Element& elem : this->raw_elements()) {
					typename SplitOCGraphType::DirectionType lifted;
					lifted.fill(false);
					for (Int i = 0; i < GraphType::SIZE; ++i) {
						lifted[i] = elem.getValue()[i];
					}
					lifted[SplitGraphType::SIZE - 1] = true;
					lifted_directions.append_in_basis_order(lifted, elem.getCoefficient());
				}

				if (lifted_directions.size() == 0) {
					continue;
				}

				SplitOCGraphType split_ocgraph(split_be.getValue(), std::move(lifted_directions));
				result.append_in_basis_order(split_ocgraph, split_be.getCoefficient());
			}

			return result;
		}

		static OCGraph OCG_F0(const GraphType& input_graph) {
			OCGraph result(input_graph, DirectionComb{});
			const signedInt source_sign = result.standardize_graph_only();
			// F0 descends from the ordinary GC orientation quotient. The
			// decorated space itself can still contain this unsigned graph.
			for (const auto& iso : *result.automorphisms)
				if (iso.graph_permutation_sign() == -1) return result;

			Element minimal = result.minimal_one_true_direction_element();
			minimal.getCoefficientRef() *= fieldType{source_sign};
			if (minimal.getCoefficient() != fieldType{0}) {
				result.append_in_basis_order(minimal);
			}

			result.sort_elements();
			return result;
		}

		// d_e H + H d_e = 1 - P, with P supported on one open per vertex.
		// Each vertex is a simplex on its incident half-edges. Contract it to
		// its first half-edge, in vertex order. Averaging before contraction
		// makes H descend through the combined-sign automorphism relations.
		// The automorphism order must be invertible in the coefficient field.
		OCGraph delta_e_homotopy() const {
			const OCGraph source = normalized_copy();
			OCGraph result(source.graph, DirectionComb{}, source.automorphisms);
			if (source.size() == 0) return result;
			const auto roots = source.minimal_true_indices_by_vertex();
			const fieldType average = fieldType{1} / fieldType{source.automorphisms->size()};

			for (const auto& elem : source.raw_elements()) {
				for (const auto& iso : *source.automorphisms) {
					DirectionType current = iso.permute(elem.getValue());
					fieldType coefficient = elem.getCoefficient() * average
						* fieldType{source.direction_isomorphism_sign(iso, elem.getValue())};
					for (Int v = 0; v < GraphType::N_VERTICES_; ++v) {
						const Int root = roots[v];
						Int count = 0, single = root;
						for (Int i = 0; i < GraphType::SIZE; ++i)
							if (current[i] && source.graph.half_edges[i] == v) { ++count; single = i; }
						if (!current[root]) {
							DirectionType lifted = current;
							lifted[root] = true;
							fieldType sign = coefficient;
							for (std::size_t i = root + 1; i < GraphType::SIZE; ++i)
								if (current[i]) sign = -sign;
							result.append_in_basis_order(lifted, sign);
						}
						// The projection of a positive-dimensional simplex is zero.
						if (count > 1) break;
						if (single != root) {
							for (std::size_t i = std::min(root, single) + 1; i < std::max(root, single); ++i)
								if (current[i]) coefficient = -coefficient;
							current[single] = false;
							current[root] = true;
						}
					}
				}
			}
			result.sort_elements();
			result.normalize_in_place();
			return result;
		}

		// Precondition: the input is edge-exact. Then d_e H(x) = x by the
		// contraction identity; no iteration limit or runtime verification.
		OCGraph delta_e_primitive() const {
			return delta_e_homotopy();
		}

		// Existing callers add d_e(correction) to their input.
		OCGraph homotopy_standardize() const {
			auto correction = delta_e_homotopy();
			correction *= fieldType{-1};
			return correction;
		}

		void standardize_and_sort() {
			standardize_graph_only();

			standardize_directions();
			this->sort_elements();
		}

		GraphType graph{};
		// Immutable after graph standardization; shared by copies and delta_e.
		Automorphisms automorphisms{};

	private:
		signedInt graph_isomorphism_sign(const IsoType& iso) const {
			return iso.graph_permutation_sign() * iso.vertex_permutation_sign();
		}

		signedInt direction_isomorphism_sign(const IsoType& iso, const DirectionType& directions) const {
			return graph_isomorphism_sign(iso) * iso.direction_sign(directions);
		}

		Element standardize_direction_element(const Element& input) const {
			if (!automorphisms) {
				return input;
			}

			const IsoType& first_iso = automorphisms->front();
			DirectionType best_value = first_iso.permute(input.getValue());
			const signedInt first_sign = direction_isomorphism_sign(first_iso, input.getValue());
			bool contains_plus = first_sign > 0;
			bool contains_minus = first_sign < 0;

			for (bigInt i = 1; i < automorphisms->size(); ++i) {
				const IsoType& iso = (*automorphisms)[i];
				const DirectionType candidate = iso.permute(input.getValue());
				const signedInt candidate_sign = direction_isomorphism_sign(iso, input.getValue());
				const signedInt comparison = candidate.compare(best_value);

				if (comparison < 0) {
					best_value = candidate;
					contains_plus = candidate_sign > 0;
					contains_minus = candidate_sign < 0;
					continue;
				}

				if (comparison == 0) {
					contains_plus = contains_plus || (candidate_sign > 0);
					contains_minus = contains_minus || (candidate_sign < 0);
				}
			}

			if (contains_plus && contains_minus) {
				return Element(best_value, fieldType{0});
			}

			const fieldType coeff = contains_plus ? input.getCoefficient() : -input.getCoefficient();
			return Element(best_value, coeff);
		}

		OCGraph normalized_copy() const {
			OCGraph copy = *this;
			copy.standardize_and_sort();
			return copy;
		}

		void normalize_in_place() {
			if (!automorphisms) {
				this->sort_elements();
			} else {
				standardize_directions();
				this->sort_elements();
			}
		}

		signedInt standardize_graph_only() {
			if (automorphisms) {
				return 1;
			}

			Standardizer standardizer;
			auto isomorphisms = standardizer.canonical_isomorphisms(graph);
			const IsoType sigma0 = isomorphisms.front();
			apply_isomorphism_to_graph_and_directions(sigma0);

			const IsoType sigma0_inverse = sigma0.inverse();
			for (auto& sigma : isomorphisms) sigma = sigma0_inverse.compose(sigma);
			automorphisms = std::make_shared<const AutomorphismList>(std::move(isomorphisms));
			return sigma0.graph_permutation_sign();
		}

		Element minimal_one_true_direction_element() const {
			DirectionType result;
			result.fill(false);
			std::array<bool, GraphType::N_VERTICES_> already_has_open{};
			std::array<Int, GraphType::N_VERTICES_> perm{};
			Int count = 0;
			for (Int i = 0; i < GraphType::SIZE; ++i) {
				const Int v = graph.half_edges[i];
				if (already_has_open[v]) continue;
				already_has_open[v] = true;
				result[i] = true;
				perm[count++] = v;
			}
			// Open flags are odd. Their vertex order cancels the extra
			// vertex-permutation sign in the decorated orientation line.
			const signedInt sign = Permutation<GraphType::N_VERTICES_>(perm).sign();
			const Element base(result, fieldType{sign});

			if (!automorphisms) {
				return base;
			}

			return standardize_direction_element(base);
		}

		void apply_isomorphism_to_graph_and_directions(const IsoType& iso) {
			graph = iso.permute(graph);

			for (Element& elem : this->raw_elements_nonconst()) {
				elem = Element(
					iso.permute(elem.getValue()),
					elem.getCoefficient() * fieldType{
						direction_isomorphism_sign(iso, elem.getValue())
					}
				);
			}
		}

		void standardize_directions() {
			std::vector<Element> standardized;
			standardized.reserve(this->size());

			for (const Element& elem : this->raw_elements()) {
				if (!has_true_half_edge_at_each_vertex(elem.getValue())) {
					continue;
				}

				Element canon = standardize_direction_element(elem);
				if (canon.getCoefficient() != fieldType{0} && has_true_half_edge_at_each_vertex(canon.getValue())) {
					standardized.push_back(std::move(canon));
				}
			}

			this->raw_elements_nonconst() = std::move(standardized);
		}

		void standardize_directions_without_vertex_check() {
			std::vector<Element> standardized;
			standardized.reserve(this->size());

			for (const Element& elem : this->raw_elements()) {
				Element canon = standardize_direction_element(elem);
				if (canon.getCoefficient() != fieldType{0}) {
					standardized.push_back(std::move(canon));
				}
			}

			this->raw_elements_nonconst() = std::move(standardized);
		}

		template <typename SomeGraphType>
		static bool has_true_half_edge_at_each_vertex(
			const SomeGraphType& some_graph,
			const GraphDirections<SomeGraphType>& directions
		) {
			std::array<bool, SomeGraphType::N_VERTICES_> seen{};

			for (Int i = 0; i < SomeGraphType::SIZE; ++i) {
				if (directions[i]) {
					seen[some_graph.half_edges[i]] = true;
				}
			}

			return std::all_of(seen.begin(), seen.end(), [](bool value) { return value; });
		}

		bool has_true_half_edge_at_each_vertex(const DirectionType& directions) const {
			return has_true_half_edge_at_each_vertex(graph, directions);
		}

		std::array<Int, GraphType::N_VERTICES_> minimal_true_indices_by_vertex() const {
			std::array<Int, GraphType::N_VERTICES_> indices{};
			std::array<bool, GraphType::N_VERTICES_> seen{};
			for (Int i = 0; i < GraphType::SIZE; ++i) {
				const Int vertex = graph.half_edges[i];
				if (!seen[vertex]) {
					seen[vertex] = true;
					indices[vertex] = i;
				}
			}
			return indices;
		}

};
