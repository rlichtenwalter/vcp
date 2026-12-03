include(FetchContent)

FetchContent_Declare(
    Catch2
    GIT_REPOSITORY https://github.com/catchorg/Catch2.git
    GIT_TAG v3.13.0
)
FetchContent_MakeAvailable(Catch2)

list(APPEND CMAKE_MODULE_PATH ${catch2_SOURCE_DIR}/extras)
include(Catch)

# --- Unit tests ---
# Each test executable is registered for CTest via catch_discover_tests.
# Sanitizer flags propagate from the root so tests exercise the same
# instrumentation as tools when VCP_SANITIZE=ON.

function(vcp_add_catch_test name)
    add_executable(${name} ${name}.cpp)
    target_link_libraries(${name} PRIVATE vcp::vcp Catch2::Catch2WithMain)
    target_compile_options(${name} PRIVATE ${VCP_WARNING_FLAGS} ${VCP_SANITIZE_FLAGS})
    target_link_options(${name}    PRIVATE ${VCP_SANITIZE_FLAGS})
    catch_discover_tests(${name})
endfunction()

vcp_add_catch_test(test_placeholder)
vcp_add_catch_test(test_square_matrix)
vcp_add_catch_test(test_graph)
vcp_add_catch_test(test_directed_graph)
vcp_add_catch_test(test_multirelational_graph)
vcp_add_catch_test(test_multirelational_directed_graph)
vcp_add_catch_test(test_vcp_dynamic_mapper)
vcp_add_catch_test(test_vcp_static_mapper)
vcp_add_catch_test(test_dense_or_sparse_map)
vcp_add_catch_test(test_vcp_3_1_0)
vcp_add_catch_test(test_vcp_3_1_1)
vcp_add_catch_test(test_vcp_3_r_0)
vcp_add_catch_test(test_vcp_4_1_0)
vcp_add_catch_test(test_vcp_4_1_1)
vcp_add_catch_test(test_vcp_4_r_0)
vcp_add_catch_test(test_vcp_4_r_1)
vcp_add_catch_test(test_vcp_differential)

# --- CLI smoke tests ---
# Each tool responds to --version and --help. These verify CLI11 wiring and
# that each binary boots without segfault.
foreach(tool IN LISTS VCP_TOOLS)
    set(cli $<TARGET_FILE:${tool}>)

    add_test(NAME ${tool}_version COMMAND ${cli} --version)
    set_tests_properties(${tool}_version PROPERTIES
        PASS_REGULAR_EXPRESSION "v[0-9]+\\.[0-9]+\\.[0-9]+")

    add_test(NAME ${tool}_help COMMAND ${cli} --help)
    set_tests_properties(${tool}_help PROPERTIES
        PASS_REGULAR_EXPRESSION "[Uu]sage")
endforeach()

# --- vcp_generate input validation ---
# Every case writes its graph into the build tree, feeds pairs on stdin and
# echoes the exit status, so one regex checks both the diagnostic and the
# status. Out-of-range ids used to index past the vertex array; unsupported
# n or r used to pass validation and print nothing with status 0.
set(VCP_GENERATE $<TARGET_FILE:vcp_generate>)
# Each case writes its own copy of the triangle graph: a shared file would be
# rewritten by one case while another is reading it under ctest -j.
# Scripts name their copy @TRIANGLE@.
function(vcp_generate_case name script regex)
    set(triangle "${CMAKE_CURRENT_BINARY_DIR}/vcp_generate_${name}_triangle.txt")
    string(REPLACE "@TRIANGLE@" "${triangle}" script "${script}")
    add_test(NAME vcp_generate_${name}
        COMMAND sh -c "printf '1 2\\n0 2\\n0 1\\n' > '${triangle}' && { ${script}; } 2>&1; echo \"exit=$?\"")
    set_tests_properties(vcp_generate_${name} PROPERTIES PASS_REGULAR_EXPRESSION "${regex}")
endfunction()

vcp_generate_case(valid_pair
    "echo '0 1' | ${VCP_GENERATE} 3 1 0 '@TRIANGLE@'"
    "^[0-9]+( [0-9]+)*\nexit=0")
vcp_generate_case(pair_out_of_range
    "echo '0 9' | ${VCP_GENERATE} 3 1 0 '@TRIANGLE@'"
    "vertex id 9 is out of range for 3 vertices.*exit=1")
vcp_generate_case(pair_at_vertex_count
    "echo '3 0' | ${VCP_GENERATE} 4 1 1 '@TRIANGLE@'"
    "vertex id 3 is out of range for 3 vertices.*exit=1")
vcp_generate_case(pair_negative
    "echo '0 -1' | ${VCP_GENERATE} 3 1 0 '@TRIANGLE@'"
    "invalid vertex id '-1'.*exit=1")
vcp_generate_case(pair_missing_second
    "echo '0' | ${VCP_GENERATE} 3 1 0 '@TRIANGLE@'"
    "missing second vertex id.*exit=1")
vcp_generate_case(graph_neighbor_out_of_range
    "printf '1 7\\n0\\n\\n' > '${CMAKE_CURRENT_BINARY_DIR}/vcp_generate_graph_neighbor_out_of_range_bad.txt' && echo '0 1' | ${VCP_GENERATE} 3 1 0 '${CMAKE_CURRENT_BINARY_DIR}/vcp_generate_graph_neighbor_out_of_range_bad.txt'"
    "neighbor id 7 on line 1 is out of range for 3 vertices.*exit=1")
foreach(args IN ITEMS "5 1 0" "8 1 0" "3 3 0" "4 31 1")
    string(REPLACE " " "_" tag "${args}")
    vcp_generate_case(rejects_${tag}
        "${VCP_GENERATE} ${args} '@TRIANGLE@' < /dev/null"
        "not in.*exit=[1-9]")
endforeach()
vcp_generate_case(pair_odd_trailing_token
    "printf '0 1\\n2\\n' | ${VCP_GENERATE} 3 1 0 '@TRIANGLE@'"
    "^[0-9]+( [0-9]+)*\nerror: vertex pair 2: missing second vertex id\nexit=1")
vcp_generate_case(pair_comma_separated
    "echo '0,1' | ${VCP_GENERATE} 3 1 0 '@TRIANGLE@'"
    "invalid vertex id '0,1'.*exit=1")
vcp_generate_case(crlf_graph
    "printf '1 2\\r\\n0 2\\r\\n0 1\\r\\n' > '@TRIANGLE@.crlf' && echo '0 1' | ${VCP_GENERATE} 3 1 0 '@TRIANGLE@.crlf'"
    "^[0-9]+( [0-9]+)*\nexit=0")
