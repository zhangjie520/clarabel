# Standalone External Consumer (`mooncakes.io` Only — Zero Local Path Dependencies)

This standalone MoonBit application demonstrates installing **`zhangjie520/clarabel`** directly from the public [`mooncakes.io`](https://mooncakes.io/docs/zhangjie520/clarabel) registry in a completely isolated directory with **zero reference to the repository source tree**.

It solves three real tasks end-to-end with input validation, error handling, and independent unscaled KKT / Farkas verification:
1. **Unmodified Maros-Mészáros `HS35.qps`** (convex QP with objective offset, published exact optimum `1/9 = 0.11111111`)
2. **Unmodified SDPLIB 1.2 `truss1.dat-s`** (7-block SDP, Borchers 1999 published optimum `-8.999996`)
3. **Explicit Unbounded LP (`DualInfeasible`)** — verifying that non-optimal problems return a certified Farkas unboundedness ray rather than a false `Solved` status.

## Reproduce in Any Clean Directory

```bash
# Copy this directory completely outside the clarabel repository
cp -r examples/mooncakes-consumer /tmp/clarabel_consumer_test
cd /tmp/clarabel_consumer_test

# Install zhangjie520/clarabel strictly from mooncakes.io and run on Wasm & Native
moon update
moon run --target wasm .
moon run --target native .
```
