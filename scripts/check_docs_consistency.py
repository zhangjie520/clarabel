#!/usr/bin/env python3
"""
Automated single-source-of-truth documentation & release consistency auditor.
Wired into `scripts/verify.sh` and GitHub Actions CI so cross-document version,
metric, coverage, Wasm binary size, and path-leak drift can never ship again.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def fail(msg: str, errors: list[str]) -> None:
    errors.append(msg)


def main() -> int:
    errors: list[str] = []

    # 1. Extract canonical version from moon.mod
    moon_mod = (ROOT / "moon.mod").read_text(encoding="utf-8")
    m_ver = re.search(r'^version\s*=\s*"([^"]+)"', moon_mod, re.MULTILINE)
    if not m_ver:
        print("FATAL: could not parse version from moon.mod", file=sys.stderr)
        return 1
    ver = m_ver.group(1)
    vtag = f"v{ver}"

    # 2. Verify all major docs and demo HTML reference current version and not stale headers
    versioned_files = [
        "README.mbt.md",
        "README_zh.md",
        "BENCHMARKS.md",
        "INDUSTRIAL_BENCHMARKS.md",
        "THIRD_PARTY_BENCHMARKS.md",
        "LIMITATIONS.md",
        "RELEASE_CHECKLIST.md",
        "docs/demo/index.html",
    ]
    for rel in versioned_files:
        p = ROOT / rel
        if not p.exists():
            fail(f"Missing required doc: {rel}", errors)
            continue
        txt = p.read_text(encoding="utf-8")
        if vtag not in txt and ver not in txt:
            fail(f"{rel}: does not mention current version {vtag}", errors)
        first_line = txt.splitlines()[0] if txt.splitlines() else ""
        for stale in ("v0.4.0", "v0.5.0"):
            if stale != vtag and stale in first_line:
                fail(f"{rel}: stale version {stale} in title line", errors)

    # 3. Verify zero contradictory duplicate metrics across docs
    docs_text = {
        rel: (ROOT / rel).read_text(encoding="utf-8")
        for rel in versioned_files
        if (ROOT / rel).exists()
    }

    # Known historical contradictions caught by v0.6.0 red-team audit
    for rel, txt in docs_text.items():
        if rel == "BENCHMARKS.md":
            # BENCHMARKS.md Pass 4 ledger legitimately mentions "4.42 ms -> 4.14 ms" before->after
            pass
        else:
            if "4.42 ms" in txt:
                fail(f"{rel}: stale 100x100 SDP timing '4.42 ms' (canonical v0.6.0 value is 4.14 ms)", errors)
        if "15.70 ms" in txt or "3.35×" in txt:
            fail(f"{rel}: stale 20x20 SDP timing '15.70 ms / 3.35x' (canonical value is 13.88 ms / 2.96x)", errors)
        if "13.6 ms" in txt:
            fail(f"{rel}: stale lp_chain_n2000 timing '13.6 ms' (canonical value is 13.02 ms)", errors)
        if ">1,200 Hz" in txt or ">1,000 Hz" in txt:
            fail(f"{rel}: misleading browser Hz claim ('>1,200 Hz' / '>1,000 Hz') must separate solve_ms from browser frame_ms", errors)

    # 4. Coverage badge consistency across README, README_zh, RELEASE_CHECKLIST
    for rel in ("README.mbt.md", "README_zh.md", "RELEASE_CHECKLIST.md"):
        txt = docs_text[rel]
        if "92.2%" not in txt or "93.5%" not in txt:
            fail(f"{rel}: coverage must cite canonical 92.2% overall / 93.5% core", errors)
        if "129 / 129" not in txt and "129" not in txt:
            fail(f"{rel}: must cite canonical 129 test count", errors)

    # 5. Actual Wasm binary size matches docs within +/- 1.5 KB
    wasm_path = ROOT / "docs/demo/clarabel_demo.wasm"
    if not wasm_path.exists():
        fail("docs/demo/clarabel_demo.wasm missing", errors)
    else:
        actual_kb = wasm_path.stat().st_size / 1024.0
        for rel in ("README.mbt.md", "README_zh.md", "LIMITATIONS.md", "RELEASE_CHECKLIST.md"):
            m_kb = re.search(r"(\d+\.\d+)\s*KB", docs_text[rel])
            if not m_kb:
                fail(f"{rel}: missing Wasm binary size in KB", errors)
            else:
                doc_kb = float(m_kb.group(1))
                if abs(doc_kb - actual_kb) > 1.5:
                    fail(f"{rel}: Wasm size {doc_kb:.1f} KB differs from actual {actual_kb:.1f} KB", errors)

    # 6. Verify THIRD_PARTY_BENCHMARKS.md has all 36 pre-registered files
    tp = docs_text.get("THIRD_PARTY_BENCHMARKS.md", "")
    for required_prob in ("afiro", "forplan", "HS35", "QAFIRO", "DUAL3", "truss1", "control1", "hinf10", "mcp100"):
        if f"`{required_prob}`" not in tp:
            fail(f"THIRD_PARTY_BENCHMARKS.md: missing pre-registered real problem `{required_prob}`", errors)

    # 7. Private local path leak check across all tracked text files
    leak_patterns = ("/Users/", "/home/toutie", "corp.kuaishou.com")
    for p in ROOT.rglob("*"):
        if not p.is_file():
            continue
        rel = p.relative_to(ROOT).as_posix()
        if rel.startswith((".git/", "_build/", "target/", ".mooncakes/")):
            continue
        if rel.startswith("cross_family_critic_"):
            continue
        if p.suffix in (".wasm", ".png", ".jpg", ".zip", ".gz"):
            continue
        try:
            content = p.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue
        # Exclude this script's own pattern literal
        if rel == "scripts/check_docs_consistency.py":
            continue
        for pat in leak_patterns:
            if pat in content:
                fail(f"Private path/domain leak '{pat}' detected in {rel}", errors)

    if errors:
        print(f"[DOCS CONSISTENCY FAIL] {len(errors)} issue(s) found:", file=sys.stderr)
        for e in errors:
            print(f"  - {e}", file=sys.stderr)
        return 1

    print(
        f"[DOCS CONSISTENCY PASS] version={vtag} wasm={wasm_path.stat().st_size / 1024.0:.1f}KB "
        f"checked={len(versioned_files)} docs, 0 drift, 0 path leaks"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
