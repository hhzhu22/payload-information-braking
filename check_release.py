"""Check the release asset before running its numerical verification suite."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

NAME = "Paper2_CNSNS_Reproduction25.zip"
SHA256 = "42f96028274cd7c22f696b34596e56852e046d9faf5ba70e75e65525f98b8ff6"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", nargs="?", type=Path, default=Path(NAME))
    parser.add_argument("--quick", action="store_true", help="Run selected results only")
    parser.add_argument("--digest-only", action="store_true", help="Check the download only")
    args = parser.parse_args()
    if not args.archive.is_file():
        parser.error(f"Download {NAME} from the release and pass its path.")
    with args.archive.open("rb") as stream:
        actual = hashlib.file_digest(stream, "sha256").hexdigest()
        if actual != SHA256:
            sys.exit(f"Archive checksum mismatch. Found {actual}. No code was run.")
        print("Verified SHA-256", actual, flush=True)
        if args.digest_only:
            return
        if not __debug__:
            sys.exit("Enable Python assertions.")
        stream.seek(0)
        with tempfile.TemporaryDirectory(prefix="braking-") as temp:
            with zipfile.ZipFile(stream) as archive:
                archive.extractall(temp)
            cmd = [sys.executable, "-B", "verify25.py"]
            if args.quick:
                cmd.append("--quick")
            subprocess.run(cmd, cwd=temp, check=True)


if __name__ == "__main__":
    main()
