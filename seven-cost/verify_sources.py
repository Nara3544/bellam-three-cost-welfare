#!/usr/bin/env python3
"""Check the seven-cost proof sources, allowing variable final newline counts."""
from hashlib import sha256
from pathlib import Path

root = Path(__file__).resolve().parent
rows = (root / "SOURCE-SHA256.txt").read_text(encoding="ascii").splitlines()
if not rows:
    raise SystemExit("Missing proof-source list")
seen = set()
for row in rows:
    digest, name = row.split("  ")
    if name in seen or name != Path(name).name or not name.endswith((".py", ".cpp")):
        raise SystemExit(f"Invalid proof source: {name}")
    seen.add(name)
    raw = (root / name).read_bytes().rstrip(b"\n") + b"\n"
    if sha256(raw).hexdigest() != digest:
        raise SystemExit(f"Source mismatch: {name}")
print("PASS", len(seen), "normalized SHA-256 source digests")
