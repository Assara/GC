#pragma once

#include "BasisElement.hpp"
#include "HasCanonized.hpp"
#include "HasCustomizedMerge.hpp"
#include <algorithm>  
#include <vector>
#include <iostream>
#include "tags.hpp"


namespace VectorSpace {

	template<typename T, typename k>
		class LinComb {
			public:
				using Element = BasisElement<T, k>;

			private:
				std::vector<Element> elements;

			public:
				LinComb() = default;

                static void serialize_header(gc_io::output& out) requires gc_io::Serializable<Element> {
                    gc_io::write_header(out,"LinComb",{1,8});
                    Element::serialize_header(out);
                }
                static void deserialize_header(gc_io::input& in) requires gc_io::Deserializable<Element> {
                    gc_io::check_header(in,"LinComb",{1,8});
                    Element::deserialize_header(in);
                }
                void serialize_raw(gc_io::output& out) const requires gc_io::Serializable<Element> {
                    gc_io::write_word(out,elements.size());
                    for(const auto& element:elements)element.serialize_raw(out);
                }
                static LinComb deserialize_raw(gc_io::input& in) requires gc_io::Deserializable<Element> {
                    const auto count=gc_io::read_word(in);
                    LinComb result;
                    if(count>result.elements.max_size())gc_io::fail("serialized LinComb too large");
                    result.elements.reserve(static_cast<std::size_t>(count));
                    for(std::uint64_t i=0;i<count;++i)
                        result.elements.push_back(Element::deserialize_raw(in));
                    return result;
                }

				void standardize_all() {
					if constexpr (!HasCanonized<T,k>) {
						return;
					} else {	
						std::vector<Element> standardized(elements.size());
						std::vector<char> keep(elements.size(), 0);

						#pragma omp parallel for schedule(dynamic)
						for (std::size_t i = 0; i < elements.size(); ++i) {
							Element canon = elements[i].getValue().canonized(elements[i]);
							if (canon.getCoefficient() != k{}) {
								standardized[i] = std::move(canon);
								keep[i] = 1;
							}
						}

						std::size_t write = 0;
						for (std::size_t read = 0; read < standardized.size(); ++read) {
							if (!keep[read]) {
								continue;
							}
							standardized[write++] = std::move(standardized[read]);
						}
						standardized.resize(write);

						elements = std::move(standardized);
					}
				}

				explicit LinComb(const BasisElement<T, k>& elem) {
					elements.push_back(elem);
					standardize_all();
				}


				explicit LinComb(const BasisElement<T, k>& elem, AssumeBasisOrderTag) {
					elements.push_back(elem);
				}

				explicit LinComb(std::vector<Element>&& elems)
					: elements(std::move(elems)) {
						standardize_and_sort();
					}

				explicit LinComb(std::vector<std::unique_ptr<T>>&& graphs, const k& coeff) {
					elements.reserve(graphs.size());
					for (auto& p : graphs) {
						if (p && coeff != k{}) elements.emplace_back(std::move(p), coeff);
					}
					standardize_and_sort();
				}

				explicit LinComb(const T& val, k coeff = k{1}) {
					elements.emplace_back(val, coeff);
					standardize_and_sort();
				}

				explicit LinComb(std::vector<Element>&& elems, AssumeBasisOrderTag) noexcept
					: elements(std::move(elems)) {}


				explicit LinComb(typename std::vector<Element>::const_iterator first,
						typename std::vector<Element>::const_iterator last)
					: elements(first, last) {}


				explicit LinComb(const T& val, AssumeBasisOrderTag, const k& coeff = k{1}) {
					elements.emplace_back(val, coeff);
				}

				void append_in_basis_order(const T& val, k coeff) {
					if (coeff == k{}) return;
					elements.emplace_back(val, coeff);
				}

				void append_in_basis_order(const Element& be) {
					elements.emplace_back(be);
				}


				void append_scaled_without_sort(const LinComb& other, const k& scalar) {
					for (const auto& term : other) {
						k c = term.getCoefficient() * scalar;
						elements.emplace_back(term.getValue(), c);
					}
				}



				bool operator==(const LinComb& other) const {
					if (size() != other.size()) {
						return false;
					}

					for (size_t i = 0; i<size(); i++) {
						if (!elements[i].total_equality(other.raw_elements()[i])) {
							return false;
						}
					}

					return true;
				}


				LinComb operator+(const LinComb& other) const {
					LinComb result;
					const auto& A = this->elements;
					const auto& B = other.elements;

					result.reserve(A.size() + B.size());

					std::size_t i = 0, j = 0;

					while (i < A.size() && j < B.size()) {
						const T& valA = A[i].getValue();
						const T& valB = B[j].getValue();

						signedInt cmp;
						if constexpr (HasCompare<T>) {
							cmp = valA.compare(valB);
						} else {
							cmp = static_cast<signedInt>((valA > valB) - (valA < valB));
						}

						if (cmp < 0) {
							result.append_in_basis_order(A[i]);
							++i;
						} else if (cmp > 0) {
							result.append_in_basis_order(B[j]);
							++j;
						} else {
							if constexpr (HasCustomizedMerge<T, k>) {
								Element merged = T::merge(A[i], B[j]);
								if (merged.getCoefficient() != k{}) {
									result.append_in_basis_order(merged);
								}
							} else {
								k sumCoeff = A[i].getCoefficient() + B[j].getCoefficient();
								if (sumCoeff != k{}) {
									result.append_in_basis_order(valA, sumCoeff);
								}
							}
							++i;
							++j;
						}
					}

					while (i < A.size()) {
						result.append_in_basis_order(A[i++]);
					}
					while (j < B.size()) {
						result.append_in_basis_order(B[j++]);
					}

					return result;
				}

				LinComb& operator+=(const LinComb& other) {
					*this = *this + other;
					return *this;
				}

				LinComb add_scaled(const LinComb& other, k scalar) {
					LinComb result;
					if (scalar == k{} || other.size() == 0) {
						return *this; 
					}

					const auto& A = this->elements;
					const auto& B = other.elements;

					result.reserve(A.size() + B.size());

					std::size_t i = 0, j = 0;

					while (i < A.size() && j < B.size()) {
						const T& valA = A[i].getValue();
						const T& valB = B[j].getValue();

						signedInt cmp;
						if constexpr (HasCompare<T>) {
							cmp = valA.compare(valB);
						} else {
							cmp = static_cast<signedInt>((valA > valB) - (valA < valB));
						}

						if (cmp < 0) {
							result.append_in_basis_order(A[i]);
							++i;
						} else if (cmp > 0) {
							result.append_in_basis_order(B[j].getValue(), B[j].getCoefficient() * scalar);
							++j;
						} else {
							if constexpr (HasCustomizedMerge<T, k>) {
								Element scaled_other(B[j].getValue(), B[j].getCoefficient() * scalar);
								Element merged = T::merge(A[i], scaled_other);
								if (merged.getCoefficient() != k{}) {
									result.append_in_basis_order(merged);
								}
							} else {
								k sumCoeff = A[i].getCoefficient() + B[j].getCoefficient() * scalar;
								if (sumCoeff != k{}) {
									result.append_in_basis_order(valA, sumCoeff);
								}
							}
							++i;
							++j;
						}
					}

					while (i < A.size()) {
						result.append_in_basis_order(A[i++]);
					}
					while (j < B.size()) {
						result.append_in_basis_order(B[j].getValue(), B[j].getCoefficient() * scalar);
						++j;
					}

					return result;
				}

				template<typename Pred>
				LinComb filtered(const Pred& predicate) const {
					LinComb result;
					result.reserve(elements.size());

					for (const auto& elem : elements) {
						if (predicate(elem.getValue())) {
							result.append_in_basis_order(elem);
						}
					}

					return result;
				}


				bigInt size() const {
					return elements.size();
				}

				bool empty() const {
					return elements.empty();
				}

				bool is_zero() const {
					return elements.empty();
				}


				void add(const LinComb& other) {
					*this += other;
				}

				auto begin() const { return elements.begin(); }
				auto end() const { return elements.end(); }


				BasisElement<T, k>& back() {
					return elements.back();
				}

				BasisElement<T, k>& front() {
					return elements.front();
				}

				const BasisElement<T, k>& front() const {
					return elements.front();
				}

				inline void reserve(size_t size) {
					elements.reserve(size);
				}

				inline void sort_without_deduplicate() {
					std::sort(elements.begin(), elements.end());
				}

				void remove_zeros() {
					elements.erase(
							std::remove_if(
								elements.begin(),
								elements.end(),
								[](const Element& e) {
								return e.getCoefficient() == static_cast<k>(0);
								}
								),
							elements.end()
							);
				}

				void sort_elements() {
					sort_without_deduplicate();
					deduplicate_sorted();
				}

				void deduplicate_sorted() {
					if (elements.size() == 0) return;
					for (std::size_t i = 0; i < elements.size()-1; ++i) {
						elements[i+1].add_if_same(elements[i]);
					}
					remove_zeros();
				}

				void standardize_and_sort() {
					standardize_all();
					sort_elements();
				}

				void shrink_to_fit() {
					elements.shrink_to_fit();
				}
				LinComb& scalar_multiply(k scalar) {
					if (scalar == 0) {
						elements.clear();
						return *this;
					}

					for (auto& be : elements) {
						be.getCoefficientRef() *= scalar;
					}
					return *this;
				}


				LinComb& operator*=(k scalar) {
					return scalar_multiply(scalar);
				}

				LinComb operator*(k scalar) const {
					LinComb result = *this;
					result.scalar_multiply(scalar);
					return result;
				}

				const std::vector<Element>& raw_elements() const {
					return elements;
				}

				std::vector<Element>& raw_elements_nonconst() {
					return elements;
				}


			public:
				void print() const {
					std::cout << "LinCombPrint: "<< std::endl;

					for (const auto& elem : elements) {
						elem.getValue().print();
						std::cout << "Coefficient: " << elem.getCoefficient() << "\n\n";
					}
				}

		};

} // namespace VectorSpace
