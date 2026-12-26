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
  assert_eq(@wasm_demo.wasm_version(), 5)
  assert_eq(@wasm_demo.output_byte_at(-1), 0)

  // 2D Drone MPC closed-loop step (first init + fast parametric reuse + telemetry + fault injection)
  let r_mpc1 = call_bridge(
    "{\"scenario\":\"mpc_2d_drone\",\"px\":-3.0,\"py\":-1.5,\"vx\":0.0,\"vy\":0.0,\"target_x\":2.8,\"target_y\":1.6,\"obs_x\":0.0,\"obs_y\":0.0,\"obs_r\":0.9,\"obstacle_enabled\":true,\"include_telemetry\":true}",
  )
  assert_true(r_mpc1.contains("\"ok\":true"))
  assert_true(r_mpc1.contains("\"status\":\"Solved\""))
  assert_true(r_mpc1.contains("\"infeasible_fault\":false"))
  assert_true(r_mpc1.contains("\"traj_x\":["))
  assert_true(r_mpc1.contains("\"telemetry\":["))

  let r_mpc_fault = call_bridge(
    "{\"scenario\":\"mpc_2d_drone\",\"px\":-1.0,\"py\":0.5,\"vx\":0.5,\"vy\":-0.2,\"target_x\":2.0,\"target_y\":1.0,\"inject_infeasible\":true}",
  )
  assert_true(r_mpc_fault.contains("\"ok\":true"))
  assert_true(r_mpc_fault.contains("\"status\":\"PrimalInfeasible\""))
  assert_true(r_mpc_fault.contains("\"infeasible_fault\":true"))
  assert_true(r_mpc_fault.contains("\"is_certified\":true"))

  let r_mpc2 = call_bridge(
    "{\"scenario\":\"mpc_2d_drone\",\"px\":-2.8,\"py\":-1.4,\"vx\":0.4,\"vy\":0.3,\"target_x\":-2.5,\"target_y\":2.0,\"obstacle_enabled\":false}",
  )
  assert_true(r_mpc2.contains("\"ok\":true"))
  assert_true(r_mpc2.contains("\"status\":\"Solved\""))

  // Sparse SDP Chordal Decomposition Lab (20x20 with dense comparison + 60x60 ladder + ring + arrow)
  let r_ch20 = call_bridge(
    "{\"scenario\":\"chordal_sdp\",\"graph\":\"chain\",\"size\":20,\"merge_method\":\"clique_graph\",\"compact\":true,\"compare_dense\":true}",
  )
  assert_true(r_ch20.contains("\"ok\":true"))
  assert_true(r_ch20.contains("\"status\":\"Solved\""))
  assert_true(r_ch20.contains("\"is_decomposed\":true"))
  assert_true(r_ch20.contains("\"dense_speedup\":"))
  assert_true(r_ch20.contains("\"is_certified\":true"))

  for g in ["ladder", "ring", "arrow"] {
    let r_chg = call_bridge(
      "{\"scenario\":\"chordal_sdp\",\"graph\":\"" +
      g +
      "\",\"size\":24,\"merge_method\":\"parent_child\",\"compact\":false}",
    )
    assert_true(r_chg.contains("\"ok\":true"))
    assert_true(r_chg.contains("\"status\":\"Solved\""))
    assert_true(r_chg.contains("\"is_decomposed\":true"))
  }

  let r_ch60 = call_bridge(
    "{\"scenario\":\"chordal_sdp\",\"graph\":\"chain\",\"size\":60,\"merge_method\":\"clique_graph\",\"compact\":true}",
  )
  assert_true(r_ch60.contains("\"ok\":true"))
  assert_true(r_ch60.contains("\"status\":\"Solved\""))
  assert_true(r_ch60.contains("\"is_decomposed\":true"))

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
  assert_true(r_mps.contains("\"s\":["))
  assert_true(r_mps.contains("\"z\":["))

  // Custom SDPA .dat-s
  let r_sdpa = call_bridge(
    "{\"scenario\":\"custom_sdpa\",\"problem_sdpa\":\"1 = mDIM\\n1 = nBLOCK\\n2 = bLOCKsTRUCT\\n1.0\\n0 1 1 1 1.0\\n0 1 1 2 1.0\\n0 1 2 2 1.0\\n1 1 1 1 1.0\\n1 1 2 2 1.0\"}",
  )
  assert_true(r_sdpa.contains("\"ok\":true"))
  assert_true(r_sdpa.contains("\"is_certified\":true"))
  assert_true(r_sdpa.contains("\"slack_blocks\":["))
  assert_true(r_sdpa.contains("\"s\":["))
  assert_true(r_sdpa.contains("\"z\":["))

  // Control-system Lyapunov Stability LMI (stable 2D, stable 3D, unstable Farkas proof)
  let r_lyap_2d = call_bridge(
    "{\"scenario\":\"lyapunov_lmi\",\"preset\":\"oscillator_2d\",\"stiffness\":2.0,\"damping\":3.0}",
  )
  assert_true(r_lyap_2d.contains("\"ok\":true"))
  assert_true(r_lyap_2d.contains("\"status\":\"Solved\""))
  assert_true(r_lyap_2d.contains("\"is_stable\":true"))
  assert_true(r_lyap_2d.contains("\"is_certified\":true"))

  let r_lyap_3d = call_bridge(
    "{\"scenario\":\"lyapunov_lmi\",\"preset\":\"attitude_3d\"}",
  )
  assert_true(r_lyap_3d.contains("\"ok\":true"))
  assert_true(r_lyap_3d.contains("\"status\":\"Solved\""))
  assert_true(r_lyap_3d.contains("\"is_stable\":true"))

  let r_lyap_unstab = call_bridge(
    "{\"scenario\":\"lyapunov_lmi\",\"preset\":\"unstable_2d\"}",
  )
  assert_true(r_lyap_unstab.contains("\"ok\":true"))
  assert_true(r_lyap_unstab.contains("\"status\":\"PrimalInfeasible\""))
  assert_true(r_lyap_unstab.contains("\"is_stable\":false"))
  assert_true(r_lyap_unstab.contains("\"is_certified\":true"))

  // Live Wasm benchmark cases (all 12)
  let bench_ids = [
    "qp_3x3", "sparse_lp_n200", "socp_portfolio_10d", "expcone_maxent_5", "powercone_pnorm_10",
    "genpower_pnorm_8", "sdp_maxcut_6x6", "sdp_mobius_8x8", "parametric_frontier_10pt",
    "mpc_12step", "sdp_chordal_chain_30", "sdp_chordal_ladder_60",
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
