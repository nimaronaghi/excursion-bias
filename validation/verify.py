"""Check numerical tables against the reviewed snapshot, including compressed payloads."""

import argparse
import gzip
import hashlib
from pathlib import Path

MANIFEST = Path(__file__).with_name("checksums.sha256")


def digest(path):
    """Hash CSV/JSON contents, independent of gzip headers and platform line endings."""
    with gzip.open(path, "rb") if path.suffix == ".gz" else path.open("rb") as f:
        return hashlib.sha256(f.read().replace(b"\r\n", b"\n")).hexdigest()


def verify(root):
    """Check every expected file, report all mismatches, and ignore unrelated output."""
    changed = []
    lines = MANIFEST.read_text(encoding="ascii").splitlines()
    if not lines:
        raise ValueError("Empty checksum manifest")
    for line in lines:
        expected, rel = line.split("  ", 1)
        try:
            if digest(root / rel) != expected:
                changed.append(rel)
        except (OSError, EOFError) as exc:
            changed.append(f"{rel} ({exc})")
    if changed:
        raise ValueError("Missing or changed numerical data\n" + "\n".join(changed))
    return len(lines)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?", default=Path("results"))
    try:
        print(f"Matched {verify(parser.parse_args().directory)} numerical files")
    except ValueError as error:
        parser.error(str(error))
