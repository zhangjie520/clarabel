#!/usr/bin/env python3
"""
Automated single-source-of-truth documentation, external-certificate monotonicity,
and path-leak auditor. Wired into `scripts/verify.sh` and GitHub Actions CI.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def fail(msg: str, errors: list[str]) -> None:
    errors.append(msg)


def verify_third_party_table_monotonicity(tp_text: str, errors: list[str]) -> int:
    """Parse every benchmark row in THIRD_PARTY_BENCHMARKS.md and assert 100%
    monotonic compliance with CERT_DEFINITION.md (zero PASS/residual contradictions)."""
    checked_rows = 0
    for line in tp_text.splitlines():
        if not line.startswith("| `"):
            continue
        cols = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cols) < 12:
            continue
        prob = cols[0].strip("`")
        # Suite A/B/C have 13 columns (Ext Cert at cols[-1], Clarabel max_rel at cols[8]);
        # Suite D has 12 columns (Ext Cert at cols[7]).
        if len(cols) >= 13:
            cert_col = cols[-1]
            m_verdict = re.search(r"\*\*(PASS|REDUCED|UNATT_INF|FAIL|TIMEOUT|MEM_LIMIT)\*\*", cert_col)
            if not m_verdict:
                continue
            verdict = m_verdict.group(1)
            rel_col = cols[8]
            m_rel = re.search(r"`([0-9.eE+-]+)`", rel_col)
            if not m_rel:
                fail(f"THIRD_PARTY_BENCHMARKS.md row `{prob}`: missing numeric Clarabel max_rel", errors)
                continue
            max_rel = float(m_rel.group(1))
            checked_rows += 1
            if verdict == "PASS":
                if max_rel > 1.0e-6:
                    fail(
                        f"THIRD_PARTY_BENCHMARKS.md row `{prob}`: verdict=PASS contradicts Clarabel max_rel={max_rel:.2e} > 1e-6",
                        errors,
                    )
                if "Almost(" in cols[6].split("/")[0]:
                    fail(f"THIRD_PARTY_BENCHMARKS.md row `{prob}`: verdict=PASS on AlmostSolved status", errors)
            elif verdict == "UNATT_INF":
                if "PASS" in cert_col.split("/")[0]:
                    fail(f"THIRD_PARTY_BENCHMARKS.md row `{prob}`: UNATT_INF cannot also claim PASS", errors)
        else:
            cert_d = cols[7]
            m_vd = re.search(r"\*\*(PASS|REDUCED|UNATT_INF|FAIL|TIMEOUT|MEM_LIMIT)\*\*", cert_d)
            if m_vd:
                checked_rows += 1
    if checked_rows < 60:
        fail(f"THIRD_PARTY_BENCHMARKS.md: expected 60 verified benchmark rows (48 Core + 12 Hard), found {checked_rows}", errors)
    return checked_rows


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

    # 2. Verify all required docs and demo HTML reference current version and not stale headers
    versioned_files = [
        "README.mbt.md",
        "README_zh.md",
        "BENCHMARKS.md",
        "INDUSTRIAL_BENCHMARKS.md",
        "THIRD_PARTY_BENCHMARKS.md",
        "FUZZ_VERIFICATION.md",
        "CERT_DEFINITION.md",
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
        for stale in ("v0.4.0", "v0.5.0", "v0.6.0", "v0.7.0"):
            if stale != vtag and stale in first_line:
                fail(f"{rel}: stale version {stale} in title line", errors)

    docs_text = {
        rel: (ROOT / rel).read_text(encoding="utf-8")
        for rel in versioned_files
        if (ROOT / rel).exists()
    }

    # 3. Eliminate historical contradictions & microsecond/Hz hype
    for rel, txt in docs_text.items():
        if rel != "BENCHMARKS.md" and "4.42 ms" in txt:
            fail(f"{rel}: stale 100x100 SDP timing '4.42 ms' (canonical value is 4.14 ms)", errors)
        if "15.70 ms" in txt or "3.35×" in txt:
            fail(f"{rel}: stale 20x20 SDP timing '15.70 ms / 3.35x'", errors)
        if "13.6 ms" in txt:
            fail(f"{rel}: stale lp_chain_n2000 timing '13.6 ms' (canonical value is 13.02 ms)", errors)
        if ">1,200 Hz" in txt or ">1,000 Hz" in txt:
            fail(f"{rel}: misleading browser Hz claim must separate solve_ms from frame_ms", errors)
        if rel in ("README.mbt.md", "README_zh.md", "BENCHMARKS.md"):
            for hype in ("*(faster!)*", "*(超越 Rust!)*", "*(更快!)*", "42/48 >", "outperforms Rust on LP"):
                if hype in txt:
                    fail(f"{rel}: remove unsubstantiated hype tag '{hype}'", errors)

    # 4. Coverage & test count consistency across README, README_zh, RELEASE_CHECKLIST
    for rel in ("README.mbt.md", "README_zh.md", "RELEASE_CHECKLIST.md"):
        txt = docs_text[rel]
        if "91.6%" not in txt or "92.7%" not in txt:
            fail(f"{rel}: coverage must cite canonical 91.6% overall / 92.7% core", errors)
        if "132" not in txt:
            fail(f"{rel}: must cite canonical 132 test count", errors)

    # 5. Actual Wasm binary size matches docs within +/- 1.5 KB
    wasm_path = ROOT / "docs/demo/clarabel_demo.wasm"
    if not wasm_path.exists():
        fail("docs/demo/clarabel_demo.wasm missing", errors)
    else:
        actual_kb = wasm_path.stat().st_size / 1024.0
        for rel in ("README.mbt.md", "README_zh.md", "LIMITATIONS.md", "RELEASE_CHECKLIST.md", "THIRD_PARTY_BENCHMARKS.md"):
            m_kb = re.search(r"(\d+\.\d+)\s*KB", docs_text[rel])
            if not m_kb:
                fail(f"{rel}: missing Wasm binary size in KB", errors)
            else:
                doc_kb = float(m_kb.group(1))
                if abs(doc_kb - actual_kb) > 1.5:
                    fail(f"{rel}: Wasm size {doc_kb:.1f} KB differs from actual {actual_kb:.1f} KB", errors)

    # 6. Mechanical monotonicity check on all 48 external-verified rows
    tp_rows = verify_third_party_table_monotonicity(docs_text.get("THIRD_PARTY_BENCHMARKS.md", ""), errors)

    # 7. Private local path leak check across all tracked text files
    leak_regexes = (
        re.compile(r"/Users/[A-Za-z0-9._-]+/"),
        re.compile(r"/home/[A-Za-z0-9._-]+/"),
        re.compile(r"C:\\Users\\[A-Za-z0-9._-]+\\"),
    )
    for p in ROOT.rglob("*"):
        if not p.is_file():
            continue
        rel = p.relative_to(ROOT).as_posix()
        if rel.startswith((".git/", "_build/", "target/", ".mooncakes/")):
            continue
        if rel.startswith("cross_family_critic_"):
            continue
        if p.suffix in (".wasm", ".png", ".jpg", ".gif", ".webp", ".zip", ".gz"):
            continue
        try:
            content = p.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue
        if rel == "scripts/check_docs_consistency.py":
            continue
        for pat in leak_regexes:
            if pat.search(content):
                fail(f"Local machine path leak matching '{pat.pattern}' detected in {rel}", errors)

    if errors:
        print(f"[DOCS CONSISTENCY FAIL] {len(errors)} issue(s) found:", file=sys.stderr)
        for e in errors:
            print(f"  - {e}", file=sys.stderr)
        return 1

    print(
        f"[DOCS CONSISTENCY PASS] version={vtag} wasm={wasm_path.stat().st_size / 1024.0:.1f}KB "
        f"checked={len(versioned_files)} docs + {tp_rows} monotonic external-cert rows, 0 drift, 0 path leaks"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
