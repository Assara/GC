#include "IO/Text.hpp"
#include "IO/File.hpp"
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <optional>
#include <random>
#include <string>
#include <tuple>
#include <vector>
#include <omp.h>

#if defined(GC_PERF_WITH_LINBOX)
#if __has_include(<givaro/modular.h>) && __has_include(<linbox/matrix/sparse-matrix.h>) && __has_include(<linbox/solutions/solve.h>)
#include <givaro/modular.h>
#include <linbox/matrix/sparse-matrix.h>
#include <linbox/solutions/solve.h>
#include <linbox/vector/vector.h>
#else
#error "GC_PERF_WITH_LINBOX was set, but LinBox/Givaro headers were not found"
#endif
#endif

#include "types.hpp"
#include "VectorSpace/lil_matrix.hpp"
#include "VectorSpace/wiedemann_helper.hpp"
#include "VectorSpace/block_wiedemann.hpp"

namespace {

struct MatrixEntry {
	std::size_t row;
	std::size_t col;
	fieldType value;
};

template <typename Fn>
double time_seconds(Fn&& fn) {
	const auto start = std::chrono::steady_clock::now();
	fn();
	const auto stop = std::chrono::steady_clock::now();
	return std::chrono::duration<double>(stop - start).count();
}

std::vector<MatrixEntry> random_entries(
	std::size_t image_dim,
	std::size_t domain_dim,
	std::size_t n_entries,
	std::uint64_t seed
) {
	std::mt19937_64 rng(seed);
	std::uniform_int_distribution<std::size_t> row_dist(0, image_dim - 1);
	std::uniform_int_distribution<std::size_t> col_dist(0, domain_dim - 1);
	std::uniform_int_distribution<std::uint64_t> coeff_dist(1, fieldType::characteristic() - 1);

	std::vector<MatrixEntry> entries;
	entries.reserve(n_entries);
	for (std::size_t i = 0; i < n_entries; ++i) {
		entries.push_back({
			row_dist(rng),
			col_dist(rng),
			fieldType{coeff_dist(rng)}
		});
	}
	return entries;
}

lil_matrix<fieldType> make_matrix(
	std::size_t image_dim,
	std::size_t domain_dim,
	const std::vector<MatrixEntry>& entries
) {
	lil_matrix<fieldType> matrix(domain_dim);
	for (const auto& entry : entries) {
		matrix.add_element(entry.row, entry.col, entry.value);
	}
	if (image_dim > 0 && domain_dim > 0) {
		matrix.add_element(image_dim - 1, domain_dim - 1, fieldType{0});
	}
	return matrix;
}

std::unique_ptr<fieldType[]> random_domain_vector(std::size_t domain_dim, std::uint64_t seed) {
	std::mt19937_64 rng(seed);
	std::uniform_int_distribution<std::uint64_t> coeff_dist(0, fieldType::characteristic() - 1);
	auto result = std::make_unique<fieldType[]>(domain_dim);
	for (std::size_t i = 0; i < domain_dim; ++i) {
		result[i] = fieldType{coeff_dist(rng)};
	}
	return result;
}

bool vectors_match(
	const std::unique_ptr<fieldType[]>& lhs,
	const std::unique_ptr<fieldType[]>& rhs,
	std::size_t size
) {
	for (std::size_t i = 0; i < size; ++i) {
		if (lhs[i] != rhs[i]) {
			return false;
		}
	}
	return true;
}

int run_solver_comparison(
	std::size_t image_dim,
	std::size_t domain_dim,
	std::size_t n_entries,
	std::uint64_t seed,
	std::size_t block_size,
	int threads
) {
	omp_set_dynamic(0);
	omp_set_num_threads(threads);
	const auto entries = random_entries(image_dim, domain_dim, n_entries, seed);
	auto matrix = make_matrix(image_dim, domain_dim, entries);
	const auto x_expected = random_domain_vector(domain_dim, seed + 1);
	const auto y = matrix.evaluate_from_dense(x_expected);

	std::cout << "solver comparison\n";
	std::cout << "image_dim = " << image_dim << '\n';
	std::cout << "domain_dim = " << domain_dim << '\n';
	std::cout << "requested entries = " << n_entries << '\n';
	std::cout << "stored entries = " << matrix.size() << '\n';
	std::cout << "field = " << fieldType::characteristic()
	          << " threads = " << threads << " block_size = " << block_size << std::endl;

	std::optional<std::unique_ptr<fieldType[]>> own_solution;
	const double own_seconds = time_seconds([&]() {
		VectorSpace::wiedemann_solver<fieldType> solver(matrix);
		own_solution = solver.solve_MX_equals_y(y);
	});
	std::cout << "own wiedemann time = " << own_seconds << " s\n";
	std::cout << "own solution found = " << (own_solution.has_value() ? "yes" : "no") << '\n';
	bool scalar_valid = false;
	if (own_solution.has_value()) {
		const auto y_check = matrix.evaluate_from_dense(*own_solution);
		scalar_valid = vectors_match(y, y_check, image_dim);
		std::cout << "own solution validates = "
		          << (scalar_valid ? "yes" : "no") << '\n';
	}

	using BlockSolver = VectorSpace::block_wiedemann_solver<fieldType>;
	BlockSolver::options config;
	config.block_size = block_size;
	config.threads = threads;
	config.seed = seed;
	config.trials = 1;
	config.log = &std::cout;
	std::vector<BlockSolver::DomainVec> block_solutions;
	BlockSolver::timing_t block_timing;
	const double block_seconds = time_seconds([&]() {
		const auto compressed = matrix.to_compressed_sparse_matrix();
		BlockSolver solver(compressed, config);
		block_solutions = solver.solve_MX_equals_y(y);
		block_timing = solver.timing;
	});
	bool block_valid = !block_solutions.empty();
	for (const auto& x : block_solutions) {
		block_valid &= vectors_match(y, matrix.evaluate_from_dense(x), image_dim);
	}
	std::cout << "block wiedemann time = " << block_seconds << " s\n";
	std::cout << "block solution validates = " << (block_valid ? "yes" : "no") << '\n';
	block_timing.gram.print("block Gram (sequence and reconstruction combined)");
	block_timing.sequence.print("block sequence and projections");
	block_timing.generator.print("block recurrence and validation");
	if (scalar_valid && block_valid) {
		std::cout << "scalar / block time = " << own_seconds / block_seconds << std::endl;
	}

#if defined(GC_PERF_WITH_LINBOX)
	using Field = Givaro::Modular<double>;
	using Matrix = LinBox::SparseMatrix<Field>;
	using Vector = LinBox::DenseVector<Field>;

	Field field(fieldType::characteristic());
	std::cout << "linbox field = GF(" << fieldType::characteristic() << ")\n";
	Matrix linbox_matrix(field, image_dim, domain_dim);
	for (const auto& entry : entries) {
		Field::Element value;
		field.init(value, entry.value.value());
		linbox_matrix.setEntry(entry.row, entry.col, value);
	}

	Vector linbox_rhs(field, image_dim);
	for (std::size_t i = 0; i < image_dim; ++i) {
		field.init(linbox_rhs[i], y[i].value());
	}
	Vector linbox_solution(field, domain_dim);

	const double linbox_seconds = time_seconds([&]() {
		LinBox::solve(
			linbox_solution,
			linbox_matrix,
			linbox_rhs,
			LinBox::RingCategories::ModularTag(),
			LinBox::Method::Wiedemann()
		);
	});
	std::cout << "linbox wiedemann time = " << linbox_seconds << " s\n";
#else
	std::cout << "linbox wiedemann time = disabled; rebuild this tool with GC_PERF_WITH_LINBOX\n";
#endif

	return scalar_valid && block_valid ? EXIT_SUCCESS : EXIT_FAILURE;
}

} // namespace

int main(int argc, char** argv) {
	const std::size_t image_dim = argc >= 2 ? gc_io::number<unsigned long long>(argv[1]) : 5000;
	const std::size_t domain_dim = argc >= 3 ? gc_io::number<unsigned long long>(argv[2]) : 5000;
	const std::size_t n_entries = argc >= 4 ? gc_io::number<unsigned long long>(argv[3]) : 50000;
	const std::uint64_t seed = argc >= 5 ? gc_io::number<unsigned long long>(argv[4]) : 17;
	const std::size_t block_size = argc >= 6 ? gc_io::number<unsigned long long>(argv[5]) : 8;
	const int threads = argc >= 7 ? gc_io::number<int>(argv[6]) : 8;

	if (image_dim == 0 || domain_dim == 0 || block_size == 0 || threads < 1) {
		std::cerr << "usage: " << argv[0] << " [image_dim] [domain_dim] [n_entries] [seed] [block_size] [threads]\n";
		return EXIT_FAILURE;
	}

	return run_solver_comparison(image_dim, domain_dim, n_entries, seed, block_size, threads);
}
