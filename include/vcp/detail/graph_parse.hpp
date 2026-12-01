// SPDX-License-Identifier: BSD-3-Clause
// Copyright (C) 2013-2026 Ryan N. Lichtenwalter

#ifndef VCP_DETAIL_GRAPH_PARSE_HPP
#define VCP_DETAIL_GRAPH_PARSE_HPP

#include <charconv>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

// Shared token handling for the four graph classes' operator>> parsers.
// The input format is one line per vertex holding space-separated neighbor
// tokens: "j" for the unirelational graphs, "j,value" for the
// multirelational ones (whose value parsing lives in
// multirelational_graph.hpp, next to the Boost dependency it needs). Every failure is reported as
// std::invalid_argument whose message starts with the parser's name ("graph parse: ...").

namespace vcp::detail {

/**
 * @brief Call @p visit for each non-empty space-separated token of @p line.
 *
 * A trailing carriage return is dropped first, so files with CRLF line
 * endings parse the same as LF files. Empty tokens, produced by doubled,
 * leading or trailing spaces, are skipped: they name no vertex.
 */
template <class Visitor> void for_each_token(std::string_view line, Visitor &&visit) {
  if (!line.empty() && line.back() == '\r') {
    line.remove_suffix(1);
  }
  std::size_t begin = 0;
  while (begin <= line.size()) {
    std::size_t end = line.find(' ', begin);
    if (end == std::string_view::npos) {
      end = line.size();
    }
    if (end > begin) {
      visit(line.substr(begin, end - begin));
    }
    begin = end + 1;
  }
}

/** @brief True iff @p token is a non-empty run of decimal digits. */
inline bool is_decimal(std::string_view token) noexcept {
  // A plain loop rather than an algorithm: CI's clang-tidy lints this header
  // standalone with interpolated flags, under which neither std::all_of
  // (modernize-use-ranges) nor std::ranges::all_of (pre-C++20 library)
  // passes.
  for (char const c : token) {
    if (c < '0' || c > '9') {
      return false;
    }
  }
  return !token.empty();
}

/**
 * @brief Parse a vertex id token.
 *
 * @param token  Token to parse; must be a whole decimal integer.
 * @param parser Parser name used as the error-message prefix.
 * @throws std::invalid_argument if the token is not a representable
 *         non-negative decimal integer.
 */
inline std::size_t parse_vertex_id(std::string_view token, std::string_view parser) {
  std::size_t value = 0;
  auto const [ptr, ec] = std::from_chars(token.data(), token.data() + token.size(), value);
  if (!is_decimal(token) || ec != std::errc{} || ptr != token.data() + token.size()) {
    throw std::invalid_argument(std::string(parser) + " parse: invalid vertex id '" +
                                std::string(token) + "'");
  }
  return value;
}

/**
 * @brief Reject neighbor ids that name no vertex.
 *
 * The vertex count is only known once every line has been read, so this
 * runs after tokenizing and before any CSR pointer is formed from an id.
 *
 * @param line_offsets `line_offsets[i]` is the index of line i's first edge.
 * @param edge_count   Total number of parsed edges.
 * @param neighbor_of  Callable mapping an edge index to its neighbor id.
 * @param parser       Parser name used as the error-message prefix.
 * @throws std::invalid_argument naming the line and id of the first
 *         neighbor id that is not below the vertex count.
 */
template <class NeighborOf>
void check_neighbor_ids(std::vector<std::size_t> const &line_offsets, std::size_t edge_count,
                        NeighborOf &&neighbor_of, std::string_view parser) {
  std::size_t const vertex_count = line_offsets.size();
  for (std::size_t line = 0; line < vertex_count; ++line) {
    std::size_t const end = line + 1 < vertex_count ? line_offsets[line + 1] : edge_count;
    for (std::size_t e = line_offsets[line]; e < end; ++e) {
      std::size_t const id = neighbor_of(e);
      if (id >= vertex_count) {
        throw std::invalid_argument(std::string(parser) + " parse: neighbor id " +
                                    std::to_string(id) + " on line " + std::to_string(line + 1) +
                                    " is out of range for " + std::to_string(vertex_count) +
                                    " vertices");
      }
    }
  }
}

} // namespace vcp::detail

#endif
