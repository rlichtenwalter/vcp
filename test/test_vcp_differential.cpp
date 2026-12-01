// Differential tests: every vcp<n, r, d> specialization against the naive
// enumeration behind the primary template (vcp::detail::for_each_pivot_subgraph).
//
// The specializations compute their vectors by merging neighbor lists and
// filling the least-connected classes by subtraction from global edge-type
// histograms. That arithmetic is where their bugs have lived (the K4
// underflow, the v2-branch copy-paste, the uncorrected v1-v2 edge in
// vcp<4, r, false>), and sum or peak invariants do not catch a count that
// lands in the wrong class. Here every ordered pivot pair of many small
// random graphs is enumerated directly, classified with the same mapper the
// specialization uses, and compared slot for slot.
//
// Classification:
//   r == 1  the specializations return a dense array indexed by element
//           address; the reference classifies with vcp_static_mapper.
//   r >= 2  the specializations return a sparse map keyed by
//           vcp_dynamic_mapper canonical address; the reference uses the
//           same mapper. Zero-count entries are dropped before comparing,
//           since the specializations may emit them and the reference never
//           does.

#include <catch2/catch_test_macros.hpp>

#include <array>
#include <cstddef>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

#include <vcp/square_matrix.hpp>
#include <vcp/vcp.hpp>
#include <vcp/vcp_dynamic_mapper.hpp>
#include <vcp/vcp_static_mapper.hpp>

namespace {

template <std::size_t r, bool d>
using graph_t = std::conditional_t<
    d, std::conditional_t<(r > 1), vcp::multirelational_directed_graph<r>, vcp::directed_graph>,
    std::conditional_t<(r > 1), vcp::multirelational_graph<r>, vcp::graph>>;

// Random graph text in the library's input format: one line per vertex,
// space-separated neighbors ("j" for r == 1, "j,value" for r > 1). An
// undirected graph lists each edge from both endpoints with the same value.
// Values are drawn from a small pool so that distinct relation classes
// recur within one graph (the overcount in vcp<4, r, false> needs two
// edges of the same class to show up away from the 4-vertex case).
template <std::size_t r, bool d>
std::string random_graph_text(std::mt19937_64 &rng, std::size_t vertex_count, double p) {
  std::bernoulli_distribution has_edge(p);
  std::vector<std::size_t> pool;
  if constexpr (r > 1) {
    std::uniform_int_distribution<std::size_t> value((std::size_t{1}), (std::size_t{1} << r) - 1);
    for (int i = 0; i < 3; ++i) {
      pool.push_back(value(rng));
    }
  } else {
    pool.push_back(1);
  }
  std::uniform_int_distribution<std::size_t> pick(0, pool.size() - 1);

  std::vector<std::map<std::size_t, std::size_t>> adjacency(vertex_count);
  for (std::size_t i = 0; i < vertex_count; ++i) {
    for (std::size_t j = d ? 0 : i + 1; j < vertex_count; ++j) {
      if (i != j && has_edge(rng)) {
        std::size_t const w = pool[pick(rng)];
        adjacency[i][j] = w;
        if (!d) {
          adjacency[j][i] = w;
        }
      }
    }
  }

  std::ostringstream os;
  for (auto const &neighbors : adjacency) {
    bool first = true;
    for (auto const &[j, w] : neighbors) {
      if (!first) {
        os << ' ';
      }
      first = false;
      os << j;
      if constexpr (r > 1) {
        os << ',' << w;
      }
    }
    os << '\n';
  }
  return os.str();
}

// Reference vector for (v1, v2) by direct enumeration, in the same shape
// the specialization returns.
template <std::size_t n, std::size_t r, bool d>
auto reference_vector(graph_t<r, d> const &g, vcp::const_vertex_iterator v1,
                      vcp::const_vertex_iterator v2) {
  if constexpr (r == 1) {
    static vcp::vcp_static_mapper const mapper(n, 1, d);
    std::array<unsigned long, vcp::vcp<n, 1, d>::element_count()> counts{};
    vcp::detail::for_each_pivot_subgraph<n, d, std::size_t>(
        g, v1, v2, [&](vcp::square_matrix<std::size_t, n> const &connectivity) {
          ++counts.at(mapper.element_address(connectivity));
        });
    return counts;
  } else {
    using address_type = typename vcp::vcp_dynamic_mapper<n, r, d>::subgraph_address_type;
    using value_type = typename vcp::multirelational_graph<r>::connectivity_address_type;
    vcp::vcp_dynamic_mapper<n, r, d> mapper;
    std::map<address_type, unsigned long> counts;
    vcp::detail::for_each_pivot_subgraph<n, d, value_type>(
        g, v1, v2, [&](vcp::square_matrix<value_type, n> const &connectivity) {
          ++counts[mapper.canonical_subgraph_address(connectivity)];
        });
    return counts;
  }
}

template <typename Map> Map without_zeros(Map const &counts) {
  Map out;
  for (auto const &[key, count] : counts) {
    if (count != 0) {
      out.emplace(key, count);
    }
  }
  return out;
}

// Compare the specialization with the reference on every ordered pivot pair
// of `graphs_per_size` random graphs at each size and density.
template <std::size_t n, std::size_t r, bool d> void check_against_reference() {
  std::mt19937_64 rng(0x5eedULL + (n * 1000) + (r * 10) + (d ? 1 : 0));
  constexpr int graphs_per_size = 4;
  for (std::size_t vertex_count = n; vertex_count <= 9; ++vertex_count) {
    for (double const p : {0.15, 0.4, 0.75}) {
      for (int trial = 0; trial < graphs_per_size; ++trial) {
        std::string const text = random_graph_text<r, d>(rng, vertex_count, p);
        std::istringstream is(text);
        graph_t<r, d> g;
        is >> g;
        REQUIRE(g.vertex_count() == vertex_count);

        vcp::vcp<n, r, d> profiler(g);
        for (std::size_t a = 0; a < vertex_count; ++a) {
          for (std::size_t b = 0; b < vertex_count; ++b) {
            if (a == b) {
              continue;
            }
            auto const v1 = g.vertices_begin() + a;
            auto const v2 = g.vertices_begin() + b;
            auto const expected = reference_vector<n, r, d>(g, v1, v2);
            auto actual = profiler.generate_vector(v1, v2);
            INFO("graph:\n" << text << "pair (" << a << ", " << b << ")");
            if constexpr (r == 1) {
              REQUIRE(actual == expected);
            } else {
              REQUIRE(without_zeros(actual) == expected);
            }
          }
        }
      }
    }
  }
}

} // namespace

TEST_CASE("vcp<3,1,false> matches naive enumeration", "[differential]") {
  check_against_reference<3, 1, false>();
}

TEST_CASE("vcp<3,1,true> matches naive enumeration", "[differential]") {
  check_against_reference<3, 1, true>();
}

TEST_CASE("vcp<4,1,false> matches naive enumeration", "[differential]") {
  check_against_reference<4, 1, false>();
}

TEST_CASE("vcp<4,1,true> matches naive enumeration", "[differential]") {
  check_against_reference<4, 1, true>();
}

TEST_CASE("vcp<3,r,false> matches naive enumeration", "[differential]") {
  check_against_reference<3, 2, false>();
  check_against_reference<3, 3, false>();
  check_against_reference<3, 30, false>();
}

TEST_CASE("vcp<3,r,true> matches naive enumeration", "[differential]") {
  check_against_reference<3, 2, true>();
  check_against_reference<3, 3, true>();
  check_against_reference<3, 30, true>();
}

TEST_CASE("vcp<4,r,false> matches naive enumeration", "[differential]") {
  check_against_reference<4, 2, false>();
  check_against_reference<4, 3, false>();
  check_against_reference<4, 30, false>();
}

TEST_CASE("vcp<4,r,true> matches naive enumeration", "[differential]") {
  check_against_reference<4, 2, true>();
  check_against_reference<4, 3, true>();
  check_against_reference<4, 30, true>();
}

TEST_CASE("primary vcp template counts every subgraph once", "[differential]") {
  // n = 5 has no specialization, so this exercises the primary template
  // (the same enumeration the reference above uses) end to end: the counts
  // over all classes must sum to C(|V| - 2, 3).
  std::istringstream is("1 2\n0 3\n0 4\n1 5\n2\n3\n");
  vcp::graph g;
  is >> g;
  REQUIRE(g.vertex_count() == 6);
  vcp::vcp<5, 1, false> profiler(g);
  auto const counts = profiler.generate_vector(g.vertices_begin(), g.vertices_begin() + 1);
  unsigned long total = 0;
  for (auto const &[address, count] : counts) {
    total += count;
  }
  CHECK(total == 4);
}
