#pragma once

#include "hqpGraph.hpp"
#include "VectorSpace/sparse_rank.hpp"
#include "IO/Text.hpp"

namespace hqp_cohomology {
template<class... T>
void write_text(FILE* file, const T&... values) {
    gc_io::text line;
    line.append(values...);
    const auto& bytes=line.str();
    if (std::fwrite(bytes.data(),1,bytes.size(),file)!=bytes.size() || std::fflush(file)) std::abort();
}
using Field = Z32783;
using Term = BasisElement<std::uint32_t,int>;
struct Matrix {
    std::size_t rows = 0;
    std::vector<std::vector<Term>> columns;
};

std::size_t rank(const Matrix& matrix) {
    if (matrix.rows == 0 || matrix.columns.empty()) return 0;
    compressed_sparse_matrix<Field> input(matrix.rows);
    for (const auto& column : matrix.columns) {
        std::vector<decltype(input)::Basis> values;
        for (const auto& term : column) values.emplace_back(term.getValue(),Field{term.getCoefficient()});
        input.add_col(values);
    }
    return VectorSpace::sparse_rank<Field>::compute(input).rank;
}

// Check composition over Z, before reducing coefficients to the finite field.
bool square_zero(const Matrix& first, const Matrix& second) {
    std::vector<std::int64_t> result(second.rows);
    std::vector<std::uint32_t> touched;
    for (const auto& column : first.columns) {
        touched.clear();
        for (const auto& a : column)
            for (const auto& b : second.columns[a.getValue()]) {
                if (result[b.getValue()] == 0) touched.push_back(b.getValue());
                result[b.getValue()] += std::int64_t(a.getCoefficient()) * b.getCoefficient();
            }
        // A successful composition leaves the accumulator zero for reuse.
        for (auto row : touched) if (result[row]) return false;
    }
    return true;
}

}
