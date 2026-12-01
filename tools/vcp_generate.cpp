// SPDX-License-Identifier: BSD-3-Clause
// Copyright (C) 2013-2026 Ryan N. Lichtenwalter

#include <array>
#include <cstddef>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <CLI/CLI.hpp>

#include <vcp/detail/graph_parse.hpp>
#include <vcp/directed_graph.hpp>
#include <vcp/graph.hpp>
#include <vcp/multirelational_directed_graph.hpp>
#include <vcp/multirelational_graph.hpp>
#include <vcp/vcp.hpp>

template <std::size_t n>
std::ostream &operator<<(std::ostream &os, std::array<unsigned long, n> const &array) {
  if (array.empty()) {
    return os;
  }
  os << array[0];
  for (std::size_t i(1); i < n; ++i) {
    os << ' ' << array[i];
  }
  os << '\n';
  return os;
}

template <typename T>
std::ostream &operator<<(std::ostream &os, std::map<T, unsigned long> const &map) {
  if (map.empty()) {
    return os;
  }
  auto it(map.begin());
  os << it->first << ',' << it->second;
  ++it;
  for (; it != map.end(); ++it) {
    os << ' ' << it->first << ',' << it->second;
  }
  os << '\n';
  return os;
}

namespace {

// Graph class the vcp<n, r, d> profilers take for a given (r, d).
template <std::size_t r, bool d>
using graph_for = std::conditional_t<
    d, std::conditional_t<(r > 1), vcp::multirelational_directed_graph<r>, vcp::directed_graph>,
    std::conditional_t<(r > 1), vcp::multirelational_graph<r>, vcp::graph>>;

// Parse one stdin pair id and check it names a vertex of the graph. Ids
// index the vertex array directly, so an unchecked id reads out of bounds.
vcp::vertex_id_t pair_vertex(std::string const &token, std::size_t pair_number,
                             std::size_t vertex_count) {
  vcp::vertex_id_t const id = vcp::detail::parse_vertex_id(token, "vertex pair");
  if (id >= vertex_count) {
    throw std::out_of_range("vertex pair " + std::to_string(pair_number) + ": vertex id " +
                            std::to_string(id) + " is out of range for " +
                            std::to_string(vertex_count) + " vertices");
  }
  return id;
}

// Load the graph, then write one VCP vector per whitespace-separated pair
// of vertex ids read from `pairs`.
template <std::size_t n, std::size_t r, bool d>
void generate(std::istream &graph_in, std::istream &pairs, std::ostream &out) {
  graph_for<r, d> g;
  graph_in >> g;
  vcp::vcp<n, r, d> profiler(g);
  std::string first;
  std::string second;
  std::size_t pair_number = 0;
  while (pairs >> first) {
    ++pair_number;
    if (!(pairs >> second)) {
      throw std::invalid_argument("vertex pair " + std::to_string(pair_number) +
                                  ": missing second vertex id");
    }
    vcp::vertex_id_t const v1 = pair_vertex(first, pair_number, g.vertex_count());
    vcp::vertex_id_t const v2 = pair_vertex(second, pair_number, g.vertex_count());
    out << profiler.generate_vector(vcp::const_vertex_iterator(g.vertices_begin() + v1),
                                    vcp::const_vertex_iterator(g.vertices_begin() + v2));
  }
}

template <std::size_t n, bool d>
void generate_for_r(std::size_t r, std::istream &graph_in, std::istream &pairs, std::ostream &out) {
  switch (r) {
  case 1:
    generate<n, 1, d>(graph_in, pairs, out);
    return;
  case 2:
    generate<n, 2, d>(graph_in, pairs, out);
    return;
  case 30:
    generate<n, 30, d>(graph_in, pairs, out);
    return;
  default:
    throw std::logic_error("unsupported r " + std::to_string(r) + " passed CLI validation");
  }
}

template <bool d>
void generate_for_n(std::size_t n, std::size_t r, std::istream &graph_in, std::istream &pairs,
                    std::ostream &out) {
  switch (n) {
  case 3:
    generate_for_r<3, d>(r, graph_in, pairs, out);
    return;
  case 4:
    generate_for_r<4, d>(r, graph_in, pairs, out);
    return;
  default:
    throw std::logic_error("unsupported n " + std::to_string(n) + " passed CLI validation");
  }
}

} // namespace

int main(int argc, char *argv[]) {
  try {
    CLI::App app{"Output VCP vectors for pairs read from standard input. Each pair is two "
                 "whitespace-separated vertex ids, each below the graph's vertex count."};
    app.set_version_flag("--version",
                         std::string("vcp_generate by Ryan N. Lichtenwalter v") + VCP_VERSION);

    std::size_t n = 0;
    std::size_t r = 0;
    std::size_t d = 0;
    std::string filename;

    // Only the (n, r) combinations instantiated by generate_for_n and
    // generate_for_r are accepted; anything else used to pass validation
    // and then print nothing.
    app.add_option("n", n, "Number of vertices in the VCP (3 or 4)")
        ->required()
        ->check(CLI::IsMember({3, 4}));
    app.add_option("r", r, "Number of relations in the VCP (1, 2 or 30)")
        ->required()
        ->check(CLI::IsMember({1, 2, 30}));
    app.add_option("d", d, "Whether the VCP considers directedness (0 or 1)")
        ->required()
        ->check(CLI::IsMember({0, 1}));
    app.add_option("graph_filename", filename, "Path to the file containing the graph")
        ->required()
        ->check(CLI::ExistingFile);

    CLI11_PARSE(app, argc, argv);

    std::ifstream file(filename, std::ifstream::in);
    if (!file) {
      std::cerr << "error opening file: " << filename << '\n';
      return 1;
    }

    if (d != 0) {
      generate_for_n<true>(n, r, file, std::cin, std::cout);
    } else {
      generate_for_n<false>(n, r, file, std::cin, std::cout);
    }

    return 0;
  } catch (std::exception const &e) {
    std::cerr << "error: " << e.what() << '\n';
    return 1;
  }
}
