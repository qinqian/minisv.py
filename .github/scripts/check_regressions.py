"""Run the complete head/base suites and reject newly failing test IDs."""

import argparse
import io
import subprocess
import sys
import tarfile
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path


def run_suite(root, report):
    result = subprocess.run(
        [sys.executable, "-m", "pytest", "tests", "-q", f"--junitxml={report}"],
        cwd=root,
        check=False,
    )
    if result.returncode not in (0, 1) or not report.exists():
        raise RuntimeError(f"Regression suite could not finish in {root}")
    cases = list(ET.parse(report).iter("testcase"))
    failures = {
        (case.get("classname"), case.get("name"))
        for case in cases
        if case.find("failure") is not None or case.find("error") is not None
    }
    if bool(result.returncode) != bool(failures):
        raise RuntimeError(f"Inconsistent pytest result in {root}")
    return failures, len(cases)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base-ref", required=True)
    parser.add_argument("--reports", default="regression-reports")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[2]
    reports = (root / args.reports).resolve()
    reports.mkdir(parents=True, exist_ok=True)
    base_sha = subprocess.check_output(
        ["git", "rev-parse", args.base_ref], cwd=root, text=True
    ).strip()
    archive = subprocess.check_output(["git", "archive", base_sha], cwd=root)
    with tempfile.TemporaryDirectory(prefix="minisv-base-") as temporary:
        base = Path(temporary)
        with tarfile.open(fileobj=io.BytesIO(archive)) as source:
            source.extractall(base, filter="data")
        baseline, base_count = run_suite(base, reports / "base.xml")
        current, head_count = run_suite(root, reports / "head.xml")
    print(f"Base {base_sha}: {base_count} tests, {len(baseline)} failures", flush=True)
    print(f"Head: {head_count} tests, {len(current)} failures", flush=True)
    for module, name in sorted(current & baseline):
        print(f"Existing base failure: {module}::{name}", flush=True)
    introduced = current - baseline
    for module, name in sorted(introduced):
        print(f"NEW FAILURE: {module}::{name}", flush=True)
    return bool(introduced)


if __name__ == "__main__":
    sys.exit(main())
