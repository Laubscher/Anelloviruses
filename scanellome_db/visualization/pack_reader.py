import argparse
import base64
import gzip
from pathlib import Path
from tempfile import TemporaryDirectory

if __package__:
    from .viewer import bundle
else:
    from viewer import bundle

HERE = Path(__file__).resolve().parent

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Build the SCANellome viewer")
    parser.add_argument(
        "package", type=Path, help="Extracted package containing dist and package.json"
    )
    parser.add_argument("--output", type=Path, default=HERE / "reader.js")
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        src, out = Path(temp) / "empty.json", Path(temp) / "reader.html"
        src.write_text(
            '{"version":"v2","meta":{"title":"SCANellome Database"},"tree":{"name":"EMPTY"}}'
        )
        bundle(src, "scanellome", out, HERE / "ui.html", args.package)
        payload = base64.b64encode(gzip.compress(out.read_bytes(), mtime=0)).decode(
            "ascii"
        )
    args.output.write_text(
        "/* Nextstrain Auspice 3.2.0 - AGPL-3.0. The viewer includes the source changes and licenses. */\n"
        + 'window.SCAN_READER="'
        + payload
        + '";\n'
    )
