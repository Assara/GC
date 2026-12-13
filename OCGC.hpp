#pragma once

#include <algorithm>
#include <vector>

#include "OCGraph.hpp"
#include "GC.hpp"
#include "VectorSpace/BasisElement.hpp"
#include "VectorSpace/LinComb.hpp"

template <typename GraphType, Int N>
struct SplitGraphN {
	using type = typename SplitGraphN<typename GraphType::SplitGraph, N - 1>::type;
};

template <typename GraphType>
struct SplitGraphN<GraphType, 0> {
	using type = GraphType;
};

template <typename GraphType>
class OCGC {
	public:
		using ThisOCGC = OCGC<GraphType>;
		using OCGraphType = OCGraph<GraphType>;
		using SplitGraphType = typename GraphType::SplitGraph;
		using SplitOCGraphType = OCGraph<SplitGraphType>;
		using SplitOCGC = OCGC<SplitGraphType>;
		using L = VectorSpace::LinComb<OCGraphType, fieldType>;
		using Base = BasisElement<OCGraphType, fieldType>;

	private:
		L vec;

	public:
		OCGC() = default;

		explicit OCGC(const Base& basis_element)
			: vec(basis_element) {}

		explicit OCGC(const Base& basis_element, AssumeBasisOrderTag)
			: vec(basis_element, AssumeBasisOrderTag{}) {}

		explicit OCGC(const OCGraphType& graph)
			: vec(graph) {}

		explicit OCGC(const OCGraphType& graph, AssumeBasisOrderTag)
			: vec(graph, AssumeBasisOrderTag{}) {}

		explicit OCGC(L lincomb)
			: vec(std::move(lincomb)) {
			standardize_and_sort();
		}

		explicit OCGC(std::vector<Base>&& elems)
			: vec(std::move(elems), AssumeBasisOrderTag{}) {
			standardize_and_sort();
		}

		explicit OCGC(std::vector<Base>&& elems, AssumeBasisOrderTag)
			: vec(std::move(elems), AssumeBasisOrderTag{}) {}

		template<class Stream>
		static void serialize_header(Stream& io) {
			L::serialize_header(io);
		}
		void serialize_raw(gc_io::output& out) const {
			vec.serialize_raw(out);
		}
		static ThisOCGC deserialize_raw(gc_io::input& in) {
			ThisOCGC result;
			result.vec = L::deserialize_raw(in);
			return result;
		}

		const L& data() const {
			return vec;
		}

		L& data_mutable() {
			return vec;
		}

		bigInt size() const {
			return vec.size();
		}

		bool empty() const {
			return vec.empty();
		}

		ThisOCGC& operator+=(const ThisOCGC& other) {
			vec += other.vec;
			return *this;
		}

		ThisOCGC operator+(const ThisOCGC& other) const {
			ThisOCGC result = *this;
			result += other;
			return result;
		}

		ThisOCGC scaled(fieldType scalar) const {
			std::vector<Base> elems;
			elems.reserve(vec.raw_elements().size());

			for (const Base& elem : vec.raw_elements()) {
				const fieldType coeff = elem.getCoefficient() * scalar;
				if (coeff != fieldType{0}) {
					elems.emplace_back(elem.getValue(), coeff);
				}
			}

			return ThisOCGC(std::move(elems));
		}

		void standardize_all() {
			auto& raw = vec.raw_elements_nonconst();
			for (Base& elem : raw) {
				elem.getValue().standardize_and_sort();
				if (elem.getValue().size() == 0) elem.set_coefficient(fieldType{0});
			}
			vec.remove_zeros();
		}

		void sort_elements() {
			vec.sort_elements();
		}

		void standardize_and_sort() {
			standardize_all();
			sort_elements();
		}

		OCGC delta_e() const {
			std::vector<Base> elems;
			elems.reserve(vec.raw_elements().size());

			for (const Base& elem : vec.raw_elements()) {
				OCGraphType image = elem.getValue().delta_e();
				if (image.size() == 0) {
					continue;
				}
				elems.emplace_back(std::move(image), elem.getCoefficient());
			}

			return OCGC(std::move(elems));
		}

		SplitOCGC delta_v() const {
			std::vector<typename SplitOCGC::Base> elems;

			for (const Base& elem : vec.raw_elements()) {
				const auto image = elem.getValue().delta_v();
				for (const auto& split_be : image.raw_elements()) {
					elems.emplace_back(
						split_be.getValue(),
						split_be.getCoefficient() * elem.getCoefficient()
					);
				}
			}

			return SplitOCGC(std::move(elems));
		}

		ThisOCGC delta_e_homotopy() const {
			std::vector<Base> correction_terms;
			correction_terms.reserve(vec.raw_elements().size());

			for (const Base& elem : vec.raw_elements()) {
				OCGraphType correction = elem.getValue().delta_e_homotopy();
				if (correction.size() != 0) {
					correction_terms.emplace_back(std::move(correction), elem.getCoefficient());
				}
			}

			return ThisOCGC(std::move(correction_terms));
		}

		// Precondition: the input is edge-exact.
		ThisOCGC delta_e_primitive() const {
			return delta_e_homotopy();
		}

};

template <typename GraphType>
Int max_vertex_valence_in_ocgc(const OCGC<GraphType>& ocgc) {
	Int best = 0;
	for (const auto& elem : ocgc.data().raw_elements()) {
		for (const Int valence : elem.getValue().graph.valence_array()) {
			best = std::max(best, valence);
		}
	}
	return best;
}


template <Int N, typename SourceGraphType>
auto OCG_Fn(const SourceGraphType& source);

template <Int N, typename SomeGCType>
auto OCG_Fn_on_GC(const SomeGCType& gc) {
	using SourceGraphType = typename SomeGCType::GraphType;
	using TargetGraphType = typename SplitGraphN<SourceGraphType, N>::type;
	using TargetOCGCType = OCGC<TargetGraphType>;

	std::vector<typename TargetOCGCType::Base> terms;

	for (const auto& be : gc.data().raw_elements()) {
		auto image = OCG_Fn<N>(be.getValue());
		for (const auto& image_be : image.data().raw_elements()) {
			terms.emplace_back(
				image_be.getValue(),
				image_be.getCoefficient() * be.getCoefficient()
			);
		}
	}

	return TargetOCGCType(std::move(terms));
}

// F_n has V+n vertices, E+n edges and V+2n open flags. Its components
// satisfy d_e F_n + d_v F_{n-1} = F_{n-1} d_GC. For at-least-trivalent
// sources the sum is finite: n <= 2E + hairs - 3V.
template <Int N, typename SourceGraphType>
auto OCG_Fn(const SourceGraphType& source) {
	if constexpr (N == 0) {
		auto image = OCGraph<SourceGraphType>::OCG_F0(source);
		return image.size() == 0 ? OCGC<SourceGraphType>{} : OCGC<SourceGraphType>(image);
	} else {
		using TargetGraphType = typename SplitGraphN<SourceGraphType, N>::type;
		using TargetOCGCType = OCGC<TargetGraphType>;
		using SourceGCType = GC<
			SourceGraphType::N_VERTICES_,
			SourceGraphType::N_EDGES_,
			SourceGraphType::N_OUT_HAIR_,
			SourceGraphType::N_IN_HAIR_,
			SourceGraphType::C_,
			SourceGraphType::D_
		>;

		SourceGCType gc(source);
		auto lhs = OCG_Fn_on_GC<N - 1>(gc.delta());
		auto rhs = OCG_Fn<N - 1>(source).delta_v();
		TargetOCGCType boundary = lhs + rhs.scaled(fieldType{-1});
		// F_n = H(F_{n-1} d_GC - d_v F_{n-1}). The defect is an edge
		// cycle. For n=1 its projection vanishes because F0 induces the
		// GC differential on edge cohomology; for n>1 it has excess opens.
		return boundary.delta_e_primitive();
	}
}
