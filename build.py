"""Build the two papers and Chinese guide, offline, with a full TeX Live.

python -I -B build.py            writes to ./build
python -I -B build.py --check    compares with the distributed PDF files
"""

import argparse
from hashlib import sha256
import os
from pathlib import Path
import re
from shutil import copyfile
import subprocess
from tempfile import TemporaryDirectory

SOURCE = Path(__file__).resolve().parent
DOCUMENTS = (
    ("w-state", "pdflatex", 3),
    ("capacity", "pdflatex", 3),
    ("guide-zh", "xelatex", 2),
)
PROBLEMS = re.compile(
    r"Overfull \\[hv]box|Missing character:|There were undefined references|"
    r"LaTeX Warning: (?:Reference|Citation|Label\(s\) may have changed)|"
    r"There were multiply-defined labels|duplicate ignored|"
    r"Package fancyhdr Warning:|Rerun to get (?:outlines|cross-references)"
)


def build(name, engine, passes, target):
    env = dict(os.environ, SOURCE_DATE_EPOCH="1798675200", FORCE_SOURCE_DATE="1")
    tex = name + ".tex"
    copyfile(SOURCE / tex, target / tex)
    command = [
        engine,
        "-no-shell-escape",
        "-interaction=nonstopmode",
        "-file-line-error",
        "-halt-on-error",
        tex,
    ]
    for _ in range(passes):
        result = subprocess.run(
            command, env=env, cwd=target, stdout=subprocess.PIPE, stderr=subprocess.STDOUT
        )
        if result.returncode:
            raise SystemExit(result.stdout.decode("utf8", errors="replace")[-3000:])
    log = (target / (name + ".log")).read_text("utf8", errors="replace")
    issues = [s for s in log.splitlines() if PROBLEMS.search(s)]
    if issues:
        raise SystemExit("Check the typesetting:\n" + "\n".join(issues))
    return target / (name + ".pdf")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument(
        "--check",
        action="store_true",
        help="verify byte equality without writing to the repository",
    )
    mode.add_argument(
        "--out",
        type=Path,
        default=Path("build"),
        help="directory for newly built PDFs (default: ./build)",
    )
    options = p.parse_args()
    if not options.check:
        if options.out.resolve() == SOURCE:
            p.error("Choose a separate output directory to preserve the release files.")
        options.out.mkdir(parents=True, exist_ok=True)
    errors = []
    with TemporaryDirectory(prefix="pair-sources-") as tmp:
        target = Path(tmp)
        copyfile(SOURCE / "pairs.sty", target / "pairs.sty")
        for name, engine, count in DOCUMENTS:
            pdf = build(name, engine, count, target)
            data = pdf.read_bytes()
            print(sha256(data).hexdigest(), pdf.name, flush=True)
            if options.check:
                if data != (SOURCE / pdf.name).read_bytes():
                    errors.append(pdf.name)
            else:
                copyfile(pdf, options.out / pdf.name)
    if errors:
        raise SystemExit(
            "PDF bytes differ from this release: "
            + ", ".join(errors)
            + ". Check the TeX distribution and fonts."
        )
    print(
        "All three PDFs are byte-identical."
        if options.check
        else "Built all three PDFs in " + str(options.out)
    )


if __name__ == "__main__":
    main()
