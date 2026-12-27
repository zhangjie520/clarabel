#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -lt 1 ]; then
  echo "Usage: $0 <github_id> [git_email]"
  echo "Example: $0 octocat octocat@users.noreply.github.com"
  exit 1
fi

GITHUB_ID="$1"
GIT_EMAIL="${2:-${GITHUB_ID}@users.noreply.github.com}"

cd "$(dirname "$0")/.."
export PATH="$HOME/.moon/bin:$PATH"

echo "==> Configuring repo-local git author (never touches global company config)"
git config user.name "$GITHUB_ID"
git config user.email "$GIT_EMAIL"

echo "==> Setting Mooncakes module name & repository URL in moon.mod and cmd/main/moon.pkg"
python3 - "$GITHUB_ID" <<'PY'
import pathlib, re, sys
gid = sys.argv[1]
mm = pathlib.Path("moon.mod")
txt = mm.read_text()
txt = re.sub(r'^name = ".*?"', f'name = "{gid}/clarabel"', txt, flags=re.M)
txt = re.sub(r'^repository = ".*?"', f'repository = "https://github.com/{gid}/clarabel"', txt, flags=re.M)
mm.write_text(txt)

mp = pathlib.Path("cmd/main/moon.pkg")
mpt = mp.read_text()
mpt = re.sub(r'"[^"]*/clarabel"|"clarabel"', f'"{gid}/clarabel"', mpt)
mp.write_text(mpt)
PY

moon fmt
moon info
moon check --deny-warn --target all
moon test --target all --release
moon package --list

echo "==> Creating clean milestone commit history (if no commits yet)"
if ! git rev-parse --verify HEAD >/dev/null 2>&1; then
  git add moon.mod moon.pkg pkg.generated.mbti .gitignore .moonignore .github/ .githooks/ LICENSE NOTICE \
          types.mbt vec_math.mbt csc.mbt amd.mbt qdldl.mbt dense.mbt clarabel.mbt
  git commit -m "feat(core): add sparse CSC matrix algebra, AMD ordering, QDLDL factorization, and dense linear algebra kernels"

  git add cones.mbt equilibration.mbt presolver.mbt kkt.mbt
  git commit -m "feat(cones): implement all 7 conic kernels, Ruiz equilibration, presolver, and KKT assembly"

  git add variables_residuals.mbt solver.mbt json_io.mbt
  git commit -m "feat(solver): implement HSDE Mehrotra predictor-corrector loop, hot updates, and JSON I/O"

  git add clarabel_wbtest.mbt clarabel_test.mbt oracle_golden_test.mbt clarabel_bench_test.mbt cmd/
  git commit -m "test: port Clarabel.rs integration suites, 25-problem Rust oracle verification, benchmarks, and CLI demo"

  git add README.mbt.md README.md README_zh.md scripts/
  git commit -m "docs: add bilingual EN/ZH README, verification pipeline, and Mooncakes publishing helper"
  echo "Created 5 milestone commits cleanly!"
else
  echo "Git history already exists; skipping automatic initial commits."
fi

echo ""
echo "Next steps:"
echo "  1. Create public GitHub repo: https://github.com/new (name: clarabel)"
echo "  2. Push main branch: git remote add origin git@github.com:${GITHUB_ID}/clarabel.git && git push -u origin main"
echo "  3. Publish to Mooncakes: moon login && moon publish"
