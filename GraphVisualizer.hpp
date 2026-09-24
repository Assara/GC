#pragma once
#include "IO/Text.hpp"
#include "IO/Filesystem.hpp"
#include "IO/File.hpp"

#include <filesystem>
#include <string>
#include <vector>

#include "VectorSpace/LinComb.hpp"
#include "graph.hpp"

class GraphVisualizer {
	public:
		struct Options {
			std::string graph_name = "G";
			bool show_edge_labels = true;
			bool show_valence_labels = true;
			bool color_by_valence = true;
		};

		template <
			Int N_VERTICES,
			Int N_EDGES,
			Int N_OUT_HAIR,
			Int N_IN_HAIR,
			signedInt c,
			signedInt d,
			typename fieldType
		>
		static std::string to_dot(
			const Graph<N_VERTICES, N_EDGES, N_OUT_HAIR, N_IN_HAIR, c, d, fieldType>& graph,
			const Options& options
		) {
			gc_io::text out;
			const auto valences = graph.valence_array();

			out.append("graph ", options.graph_name, " {\n");
			out.append("  layout=neato;\n");
			out.append("  overlap=false;\n");
			out.append("  splines=true;\n");
			out.append("  node [shape=circle, style=filled, fillcolor=white, fontname=\"Helvetica\"];\n");
			out.append("  edge [fontname=\"Helvetica\"];\n");

			for (Int v = 0; v < N_VERTICES; ++v) {
				out.append("  v", +v, " [label=\"");
				if (options.show_valence_labels) {
					out.append(+v, " (", +valences[v], ")");
				} else {
					out.append(+v);
				}
				out.append("\"");

				if (options.color_by_valence) {
					out.append(", fillcolor=\"", color_for_valence(valences[v]), "\"");
				}

				out.append("];\n");
			}

			for (Int e = 0; e < N_EDGES; ++e) {
				auto [u, v] = graph.getEdge(e);
				out.append("  v", +u, " -- v", +v);
				if (options.show_edge_labels) {
					out.append(" [label=\"", +e, "\"]");
				}
				out.append(";\n");
			}

			out.append("}\n");
			return out.str();
		}

		template <
			Int N_VERTICES,
			Int N_EDGES,
			Int N_OUT_HAIR,
			Int N_IN_HAIR,
			signedInt c,
			signedInt d,
			typename fieldType
		>
		static std::string to_dot(
			const Graph<N_VERTICES, N_EDGES, N_OUT_HAIR, N_IN_HAIR, c, d, fieldType>& graph
		) {
			return to_dot(graph, Options{});
		}

		template <
			Int N_VERTICES,
			Int N_EDGES,
			Int N_OUT_HAIR,
			Int N_IN_HAIR,
			signedInt c,
			signedInt d,
			typename fieldType
		>
		static void write_dot(
			const std::filesystem::path& output_path,
			const Graph<N_VERTICES, N_EDGES, N_OUT_HAIR, N_IN_HAIR, c, d, fieldType>& graph,
			const Options& options
		) {
			gc_io::output out(output_path);
			out.append(to_dot(graph, options));
		}

		template <
			Int N_VERTICES,
			Int N_EDGES,
			Int N_OUT_HAIR,
			Int N_IN_HAIR,
			signedInt c,
			signedInt d,
			typename fieldType
		>
		static void write_dot(
			const std::filesystem::path& output_path,
			const Graph<N_VERTICES, N_EDGES, N_OUT_HAIR, N_IN_HAIR, c, d, fieldType>& graph
		) {
			write_dot(output_path, graph, Options{});
		}

		template <typename GraphType, typename fieldType>
		static void write_lincomb_dot_files(
			const std::filesystem::path& output_dir,
			const VectorSpace::LinComb<GraphType, fieldType>& lincomb,
			const std::string& prefix,
			const Options& options
		) {
			gc_io::create_directories(output_dir);

			std::size_t index = 0;
			for (const auto& be : lincomb) {
				Options current = options;
				current.graph_name = prefix + "_" + std::to_string(index);

				const auto output_path = output_dir / (current.graph_name + ".dot");
				gc_io::output out(output_path);
				out.append("// coefficient: ", be.getCoefficient(), "\n");
				out.append(to_dot(be.getValue(), current));
				++index;
			}
		}

		template <typename GraphType, typename fieldType>
		static void write_lincomb_dot_files(
			const std::filesystem::path& output_dir,
			const VectorSpace::LinComb<GraphType, fieldType>& lincomb,
			const std::string& prefix = "graph"
		) {
			write_lincomb_dot_files(output_dir, lincomb, prefix, Options{});
		}

	private:
		static const char* color_for_valence(Int valence) {
			switch (valence) {
				case 0: return "#f5f5f5";
				case 1: return "#d9edf7";
				case 2: return "#dff0d8";
				case 3: return "#fcf8e3";
				case 4: return "#f2dede";
				default: return "#e8d5ff";
			}
		}
};
