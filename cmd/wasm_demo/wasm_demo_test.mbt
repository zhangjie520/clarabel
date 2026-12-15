///|
/// Unit tests verifying the JSON byte-buffer bridge used by the WebAssembly browser demo.

///|
fn call_bridge(req : String) -> String {
  @wasm_demo.input_reset()
  for ch in req {
    @wasm_demo.input_push_byte(ch.to_int())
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
  assert_eq(@wasm_demo.wasm_version(), 1)

  let r_port = call_bridge(
    "{\"scenario\":\"portfolio\",\"risk_aversion\":0.25,\"max_volatility\":0.12,\"max_weight\":0.45}",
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

  let r_maxcut = call_bridge(
    "{\"scenario\":\"maxcut\",\"graph\":\"c5\",\"chord_weight\":1.0}",
  )
  assert_true(r_maxcut.contains("\"ok\":true"))
  assert_true(r_maxcut.contains("\"rounded_cut_value\":4"))
  assert_true(r_maxcut.contains("\"is_certified\":true"))

  let r_err = call_bridge("{\"scenario\":\"unknown\"}")
  assert_true(r_err.contains("\"ok\":false"))
}
