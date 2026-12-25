///|
/// Unit tests verifying the JSON byte-buffer bridge used by the WebAssembly browser demo,
/// including Portfolio SOCP, Max-Cut SDP, Max-Entropy ExpCone, Custom JSON/MPS/SDPA,
/// and all 10 live Wasm benchmark cases.

///|
fn call_bridge(req : String) -> String {
  @wasm_demo.input_reset()
  for ch in req {
    let cp = ch.to_int()
    if cp < 0x80 {
      @wasm_demo.input_push_byte(cp)
    } else if cp < 0x800 {
      @wasm_demo.input_push_byte(0xC0 | (cp >> 6))
      @wasm_demo.input_push_byte(0x80 | (cp & 0x3F))
    } else {
      @wasm_demo.input_push_byte(0xE0 | (cp >> 12))
      @wasm_demo.input_push_byte(0x80 | ((cp >> 6) & 0x3F))
      @wasm_demo.input_push_byte(0x80 | (cp & 0x3F))
    }
  }
  let n = @wasm_demo.solve_request()
  let sb = StringBuilder()
  for i in 0..<n {
    sb.write_char(Int32::unsafe_to_char(@wasm_demo.output_byte_at(i)))
  }
  sb.to_string()
}

///|
test "wasm_demo_bridge_all_scenarios" {
  assert_eq(@wasm_demo.wasm_version(), 2)
  assert_eq(@wasm_demo.output_byte_at(-1), 0)

  let r_port = call_bridge(
    "{\"scenario\":\"portfolio\",\"risk_aversion\":0.25,\"max_volatility\":0.12,\"max_weight\":0.45,\"returns\":[0.11,0.13,0.06,0.035,0.075]}",
  )
  assert_true(r_port.contains("\"ok\":true"))
  assert_true(r_port.contains("\"status\":\"Solved\""))
  assert_true(r_port.contains("\"is_certified\":true"))
  assert_true(r_port.contains("\"frontier\":["))
  assert_true(r_port.contains("\"telemetry\":["))

  let r_maxent = call_bridge(
    "{\"scenario\":\"maxent\",\"n_states\":5,\"target_mean\":4.0}",
  )
  assert_true(r_maxent.contains("\"ok\":true"))
  assert_true(r_maxent.contains("\"is_certified\":true"))

  for g in ["c5", "k4", "prism6", "mobius8"] {
    let r_mc = call_bridge(
      "{\"scenario\":\"maxcut\",\"graph\":\"" + g + "\",\"chord_weight\":1.0}",
    )
    assert_true(r_mc.contains("\"ok\":true"))
    assert_true(r_mc.contains("\"is_certified\":true"))
  }

  // Custom JSON
  let r_json = call_bridge(
    "{\"scenario\":\"custom_json\",\"problem_json\":\"{\\\"P\\\":{\\\"m\\\":1,\\\"n\\\":1,\\\"colptr\\\":[0,1],\\\"rowval\\\":[0],\\\"nzval\\\":[2.0]},\\\"q\\\":[-2.0],\\\"A\\\":{\\\"m\\\":1,\\\"n\\\":1,\\\"colptr\\\":[0,1],\\\"rowval\\\":[0],\\\"nzval\\\":[-1.0]},\\\"b\\\":[0.0],\\\"cones\\\":[{\\\"NonnegativeConeT\\\":1}]}\"}",
  )
  assert_true(r_json.contains("\"ok\":true"))
  assert_true(r_json.contains("\"status\":\"Solved\""))

  // Custom MPS/QPS
  let r_mps = call_bridge(
    "{\"scenario\":\"custom_mps\",\"problem_mps\":\"NAME QP\\nROWS\\n N OBJ\\n E SUM1\\nCOLUMNS\\n X1 OBJ 1.0 SUM1 1.0\\n X2 OBJ 1.0 SUM1 1.0\\nRHS\\n B SUM1 1.0\\nBOUNDS\\n UP BND X1 0.7\\n UP BND X2 0.7\\nQUADOBJ\\n X1 X1 4.0\\n X2 X1 1.0\\n X2 X2 2.0\\nENDATA\"}",
  )
  assert_true(r_mps.contains("\"ok\":true"))
  assert_true(r_mps.contains("\"is_certified\":true"))
  assert_true(r_mps.contains("\"true_obj\":1.88"))

  // Custom SDPA .dat-s
  let r_sdpa = call_bridge(
    "{\"scenario\":\"custom_sdpa\",\"problem_sdpa\":\"1 = mDIM\\n1 = nBLOCK\\n2 = bLOCKsTRUCT\\n1.0\\n0 1 1 1 1.0\\n0 1 1 2 1.0\\n0 1 2 2 1.0\\n1 1 1 1 1.0\\n1 1 2 2 1.0\"}",
  )
  assert_true(r_sdpa.contains("\"ok\":true"))
  assert_true(r_sdpa.contains("\"is_certified\":true"))
  assert_true(r_sdpa.contains("\"slack_blocks\":["))

  // Live Wasm benchmark cases (all 10)
  let bench_ids = [
    "qp_3x3", "sparse_lp_n200", "socp_portfolio_10d", "expcone_maxent_5", "powercone_pnorm_10",
    "genpower_pnorm_8", "sdp_maxcut_6x6", "sdp_mobius_8x8", "parametric_frontier_10pt",
    "mpc_12step",
  ]
  for cid in bench_ids {
    let rb = call_bridge(
      "{\"scenario\":\"bench_case\",\"case_id\":\"" + cid + "\",\"repeats\":1}",
    )
    assert_true(rb.contains("\"ok\":true"))
    assert_true(rb.contains("\"is_certified\":true"))
  }

  // Error handling & non-object requests
  assert_true(
    call_bridge("{\"scenario\":\"unknown\"}").contains("\"ok\":false"),
  )
  assert_true(call_bridge("[1,2,3]").contains("\"ok\":false"))
  assert_true(
    call_bridge("{\"scenario\":\"custom_mps\",\"problem_mps\":\"\"}").contains(
      "\"ok\":false",
    ),
  )
  assert_true(
    call_bridge("{\"scenario\":\"custom_sdpa\",\"problem_sdpa\":\"\"}").contains(
      "\"ok\":false",
    ),
  )
  assert_true(
    call_bridge("{\"scenario\":\"bench_case\",\"case_id\":\"nope\"}").contains(
      "\"ok\":false",
    ),
  )
  assert_true(
    call_bridge("{\"scenario\":\"maxent\",\"n_states\":1}").contains(
      "\"ok\":false",
    ),
  )
  assert_true(
    call_bridge("{\"scenario\":\"maxent\",\"n_states\":5,\"target_mean\":9.0}").contains(
      "\"ok\":false",
    ),
  )
}
