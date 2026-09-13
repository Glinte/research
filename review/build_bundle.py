"""Build a deterministic, explicitly scoped review archive (standard library)."""

from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


FILES = (
    "README.md", "problem.md", "proofs.md", "literature.md", "audit.md",
    "ledger-reconciliation.md", "check.py", "checks.json", "build_bundle.py",
)


def build():
    directory = Path(__file__).resolve().parent
    output = directory / "snaperz-review.zip"
    # Read everything before opening the output, so missing inputs fail early.
    contents = [(name, (directory / name).read_bytes()) for name in FILES]
    with ZipFile(output, "w", compression=ZIP_DEFLATED, compresslevel=9) as archive:
        for name, content in contents:
            info = ZipInfo("snaperz-review/" + name, (2026, 9, 14, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            info.compress_type = ZIP_DEFLATED
            archive.writestr(info, content, compresslevel=9)
    return output


if __name__ == "__main__":
    print(build())
