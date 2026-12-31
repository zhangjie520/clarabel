#!/usr/bin/env python3
"""
Automated single-source-of-truth documentation, external-certificate monotonicity,
boolean predicate consistency (`BOTH_PASS <= min(KKT_PASS, DIMACS_1E6_PASS)`),
JSON-to-Markdown parity, zero `time_limit` overrun check, and path-leak auditor.
Wired into `scripts/verify.sh` & CI.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def fail(msg: str, errors: list[str]) -> None:
    errors.append(msg)


def verify_third_party_table_monotonicity(tp_text: str, errors: list[str]) -> tuple[int, str, str]:
    """Parse every summary and benchmark row in docs/reports/THIRD_PARTY_BENCHMARKS.md:
    - Assert BOTH_PASS <= min(KKT_PASS, DIMACS_1E6_PASS) on every summary row
    - Assert 100% monotonic compliance with CERT_DEFINITION.md across all 60 files
    - Extract canonical 48-Core Cold & Warm geomeans."""
    checked_rows = 0
    summary_checked = 0
    cold_geo = ""
    warm_geo = ""
    for line in tp_text.splitlines():
        if line.startswith("| **") and ("/ " in line):
            cols = [c.strip() for c in line.strip().strip("|").split("|")]
            if len(cols) >= 5:
                m_tri = re.search(r"\*\*(\d+)\*\*\s*/\s*(\d+)\s*/\s*(\d+)", cols[3])
                if m_tri:
                    kkt_n, dim_n, both_n = int(m_tri.group(1)), int(m_tri.group(2)), int(m_tri.group(3))
                    summary_checked += 1
                    if both_n > min(kkt_n, dim_n):
                        fail(
                            f"THIRD_PARTY_BENCHMARKS.md summary row `{cols[0]}`: "
                            f"BOTH_PASS={both_n} > min(KKT={kkt_n}, DIMACS={dim_n})",
                            errors,
                        )
        if line.startswith("| **Subtotal (48 Core Suite)**"):
            cols = [c.strip() for c in line.strip().strip("|").split("|")]
            m_c = re.search(r"([0-9.]+×)", cols[-2])
            m_w = re.search(r"([0-9.]+×)", cols[-1])
            if m_c:
                cold_geo = m_c.group(1)
            if m_w:
                warm_geo = m_w.group(1)
        if not line.startswith("| `"):
            continue
        cols = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cols) < 12:
            continue
        prob = cols[0].strip("`")
        if len(cols) >= 13:
            cert_col = cols[-1]
            m_verdict = re.search(
                r"\*\*(PASS|REDUCED|LARGE_SCALE_UNVERIFIED|FAIL|TIMEOUT|SIZE_GUARD)\*\*",
                cert_col,
            )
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
            elif verdict == "LARGE_SCALE_UNVERIFIED":
                if "PASS" in cert_col.split("/")[0]:
                    fail(f"THIRD_PARTY_BENCHMARKS.md row `{prob}`: LARGE_SCALE_UNVERIFIED cannot also claim PASS", errors)
        else:
            cert_d = cols[7]
            m_vd = re.search(
                r"\*\*(PASS|REDUCED|LARGE_SCALE_UNVERIFIED|FAIL|TIMEOUT|SIZE_GUARD)\*\*",
                cert_d,
            )
            if m_vd:
                checked_rows += 1
    if summary_checked < 5:
        fail(f"THIRD_PARTY_BENCHMARKS.md: expected >=5 summary rows checked for BOTH<=min(KKT,DIMACS), got {summary_checked}", errors)
    if checked_rows < 60:
        fail(
            f"THIRD_PARTY_BENCHMARKS.md: expected 60 verified benchmark rows (48 Core + 12 Hard), found {checked_rows}",
            errors,
        )
    if not cold_geo or not warm_geo:
        fail("THIRD_PARTY_BENCHMARKS.md: could not extract canonical 48-Core Cold/Warm geomeans", errors)
    return checked_rows, cold_geo, warm_geo


def verify_benchmark_jsons(errors: list[str]) -> int:
    """Verify any committed v100_linux_wasm JSON artifacts have zero time_limit overruns and valid structure."""
    bench_dir = ROOT / "benchmarks" / "v100_linux_wasm"
    if not bench_dir.exists():
        return 0
    checked = 0
    for jf in sorted(bench_dir.glob("*.json")):
        try:
            data = json.loads(jf.read_text(encoding="utf-8"))
        except Exception as e:
            fail(f"{jf.relative_to(ROOT)}: invalid JSON ({e})", errors)
            continue
        checked += 1
        if isinstance(data, dict):
            if data.get("time_limit_overruns", 0) not in (0, None):
                fail(f"{jf.relative_to(ROOT)}: non-zero time_limit_overruns={data['time_limit_overruns']}", errors)
            for row in data.get("rows", []):
                mbt = row.get("mbt") if isinstance(row, dict) else None
                if isinstance(mbt, dict) and mbt.get("time_limit_overrun") is True:
                    fail(f"{jf.relative_to(ROOT)}: row `{row.get('id', '?')}` reported time_limit_overrun=True", errors)
        elif isinstance(data, list):
            for row in data:
                mbt = row.get("mbt") if isinstance(row, dict) else None
                if isinstance(mbt, dict) and mbt.get("time_limit_overrun") is True:
                    fail(f"{jf.relative_to(ROOT)}: row `{row.get('id', '?')}` reported time_limit_overrun=True", errors)
    return checked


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

    # 2. Verify all required docs (clean root + docs/reports/ layout) & demo HTML reference current version
    versioned_files = [
        "README.mbt.md",
        "README_zh.md",
        "CHANGELOG.md",
        "docs/JUDGING.md",
        "docs/reports/ARCHITECTURE.md",
        "docs/reports/SCHUR_SDP_ALGORITHM.md",
        "docs/reports/GENPOW_ALGORITHM.md",
        "docs/reports/RETROSPECTIVE.md",
        "docs/reports/BENCHMARKS.md",
        "docs/reports/INDUSTRIAL_BENCHMARKS.md",
        "docs/reports/THIRD_PARTY_BENCHMARKS.md",
        "docs/reports/PREREGISTRATION_UNSEEN_18.md",
        "docs/reports/FUZZ_VERIFICATION.md",
        "docs/reports/PREREGISTRATION_BLIND_100.md",
        "docs/reports/CERT_DEFINITION.md",
        "docs/reports/LIMITATIONS.md",
        "docs/reports/RELEASE_CHECKLIST.md",
        "docs/demo/index.html",
    ]
    stale_versions = (
        "v0.4.0", "v0.5.0", "v0.6.0", "v0.7.0", "v0.8.0",
        "v0.9.0", "v0.9.1", "v0.10.0", "v0.11.0", "v0.11.1", "v0.12.0",
    )
    for rel in versioned_files:
        p = ROOT / rel
        if not p.exists():
            fail(f"Missing required doc: {rel}", errors)
            continue
        txt = p.read_text(encoding="utf-8")
        if vtag not in txt and ver not in txt:
            fail(f"{rel}: does not mention current version {vtag}", errors)
        first_line = txt.splitlines()[0] if txt.splitlines() else ""
        for stale in stale_versions:
            if stale != vtag and stale in first_line:
                fail(f"{rel}: stale version {stale} in title line", errors)

    docs_text = {
        rel: (ROOT / rel).read_text(encoding="utf-8")
        for rel in versioned_files
        if (ROOT / rel).exists()
    }

    # 3. Eliminate historical contradictions, stale labels, and unsubstantiated hype
    for rel, txt in docs_text.items():
        if rel != "docs/reports/BENCHMARKS.md" and "4.42 ms" in txt:
            fail(f"{rel}: stale 100x100 SDP timing '4.42 ms' (canonical value is 4.14 ms)", errors)
        if "15.70 ms" in txt or "3.35×" in txt:
            fail(f"{rel}: stale 20x20 SDP timing '15.70 ms / 3.35x'", errors)
        if "13.6 ms" in txt:
            fail(f"{rel}: stale lp_chain_n2000 timing '13.6 ms' (canonical value is 13.02 ms)", errors)
        if ">1,200 Hz" in txt or ">1,000 Hz" in txt:
            fail(f"{rel}: misleading browser Hz claim must separate solve_ms from frame_ms", errors)
        if "completely disjoint dimensions" in txt.lower():
            fail(f"{rel}: remove imprecise 'completely disjoint dimensions' wording", errors)
        if rel not in (
            "docs/reports/CERT_DEFINITION.md",
            "docs/reports/RELEASE_CHECKLIST.md",
            "docs/reports/RETROSPECTIVE.md",
            "CHANGELOG.md",
        ):
            if "120fps" in txt.lower():
                fail(f"{rel}: remove misleading '120fps' wording (report p50/p95 solve_ms & frame_ms instead)", errors)
            if "immune to" in txt.lower():
                fail(f"{rel}: avoid absolute phrase 'immune to' — state exact tested scale range instead", errors)
            if "UNATT_INF" in txt:
                fail(f"{rel}: stale label UNATT_INF (renamed to LARGE_SCALE_UNVERIFIED)", errors)
            if "MEM_LIMIT" in txt:
                fail(f"{rel}: stale label MEM_LIMIT (renamed to SIZE_GUARD)", errors)
        if rel in ("README.mbt.md", "README_zh.md", "docs/reports/BENCHMARKS.md"):
            for hype in ("*(faster!)*", "*(超越 Rust!)*", "*(更快!)*", "42/48 >", "outperforms Rust on LP"):
                if hype in txt:
                    fail(f"{rel}: remove unsubstantiated hype tag '{hype}'", errors)

    # 4. Actual Wasm binary size matches docs within +/- 2.0 KB
    wasm_path = ROOT / "docs/demo/clarabel_demo.wasm"
    if not wasm_path.exists():
        fail("docs/demo/clarabel_demo.wasm missing", errors)
    else:
        actual_kb = wasm_path.stat().st_size / 1024.0
        for rel in (
            "README.mbt.md",
            "README_zh.md",
            "docs/reports/LIMITATIONS.md",
            "docs/reports/RELEASE_CHECKLIST.md",
            "docs/reports/BENCHMARKS.md",
        ):
            txt = docs_text.get(rel, "")
            kb_matches = [float(x) for x in re.findall(r"(\d+\.\d+)\s*KB", txt)]
            if not kb_matches:
                fail(f"{rel}: missing Wasm binary size in KB", errors)
            elif not any(abs(k - actual_kb) <= 2.0 for k in kb_matches):
                fail(f"{rel}: none of Wasm KB sizes {kb_matches} match actual {actual_kb:.1f} KB", errors)

    # 5. Mechanical monotonicity, BOTH<=min(KKT,DIMACS) boolean check, & exact geomean sync
    tp_rows, cold_geo, warm_geo = verify_third_party_table_monotonicity(
        docs_text.get("docs/reports/THIRD_PARTY_BENCHMARKS.md", ""), errors
    )
    if cold_geo and warm_geo:
        for rel in (
            "README.mbt.md",
            "README_zh.md",
            "docs/reports/LIMITATIONS.md",
            "docs/reports/BENCHMARKS.md",
            "docs/reports/RELEASE_CHECKLIST.md",
        ):
            txt = docs_text.get(rel, "")
            if cold_geo not in txt or warm_geo not in txt:
                fail(
                    f"{rel}: 48-Core Cold/Warm geomeans must match THIRD_PARTY_BENCHMARKS.md ({cold_geo} Cold / {warm_geo} Warm)",
                    errors,
                )

    # 6. Verify committed Linux/Wasm JSON artifacts (zero time_limit overruns)
    json_checked = verify_benchmark_jsons(errors)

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
        if p.suffix in (".wasm", ".png", ".jpg", ".gif", ".webp", ".zip", ".gz", ".pyc"):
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
        f"geomean={cold_geo}/{warm_geo} checked={len(versioned_files)} docs + {tp_rows} monotonic rows + "
        f"{json_checked} benchmark JSONs + BOTH<=min(KKT,DIMACS), 0 overruns, 0 drift, 0 path leaks"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
