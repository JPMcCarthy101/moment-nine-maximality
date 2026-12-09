"""Check the exact computational identity and the versioned repository payload."""
from pathlib import Path
import argparse
import hashlib
import json

ROOT = Path(__file__).resolve().parents[1]
CORE_ID = "4fbd4ab448247070b429896a28f9ca67097d31f9dbd34fd2f6bd040f208be734"

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def payload():
    return {
        str(p.relative_to(ROOT)): sha(p)
        for p in sorted(ROOT.rglob("*")) if p.is_file()
        and p.name != "MANIFEST.json"
        and p.relative_to(ROOT).parts[0] not in {".git", ".venv", "verification"}
        and "__pycache__" not in p.relative_to(ROOT).parts
        and p.suffix not in {".pyc", ".pyo"}
    }

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the payload manifest after an intentional release change")
    args = parser.parse_args()
    core = json.loads((ROOT / "records/historical-r4/source_data_manifest.json").read_text())
    actual_core_paths = {"VERSION"} | {
        str(p.relative_to(ROOT)) for pattern in ("*.py", "*.json", "*.txt")
        for p in (ROOT / "supplement").glob(pattern)
    }
    if actual_core_paths != set(core["files"]):
        raise SystemExit("Computational file set differs from the preserved 25-file version.")
    identity = hashlib.sha256(json.dumps(core["files"], sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    if identity != CORE_ID or core["identity_sha256"] != CORE_ID or len(core["files"]) != 25:
        raise SystemExit("Computational manifest identity mismatch.")
    for path, digest in core["files"].items():
        if sha(ROOT / path) != digest:
            raise SystemExit("Computational file changed: " + path)
    historical = json.loads((ROOT / "records/historical-r4/summary.json").read_text())
    if not historical["success"] or len(historical["stages"]) != 12:
        raise SystemExit("Historical execution summary is incomplete.")
    for stage in historical["stages"]:
        if sha(ROOT / "records/historical-r4" / stage["log"]) != stage["log_sha256"]:
            raise SystemExit("Historical log changed: " + stage["log"])
    editorial = json.loads((ROOT / "records/editorial-r5/editorial_execution.json").read_text())
    for name, key in [("editorial_checks.py", "script_sha256"), ("editorial_checks.log", "log_sha256")]:
        if sha(ROOT / "records/editorial-r5" / name) != editorial[key]:
            raise SystemExit("Historical editorial record changed: " + name)
    actual = payload()
    manifest_path = ROOT / "MANIFEST.json"
    if args.write:
        manifest_path.write_text(json.dumps({
            "schema": 1,
            "computational_identity_sha256": CORE_ID,
            "rule": "SHA-256 of every repository payload file except MANIFEST.json; root .git/.venv/verification, any __pycache__, and Python bytecode are excluded. Archived verification records below records/ are included.",
            "files": actual
        }, indent=2) + "\n")
    else:
        expected = json.loads(manifest_path.read_text())["files"]
        if actual != expected:
            changed = sorted(k for k in set(actual) | set(expected) if actual.get(k) != expected.get(k))
            raise SystemExit("Repository manifest mismatch: " + ", ".join(changed))
    print("PASS: 25 unchanged computational files; 12 original execution logs; original editorial script/log;", len(actual), "repository payload files.")

if __name__ == "__main__":
    main()
