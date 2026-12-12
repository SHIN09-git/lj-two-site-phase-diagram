"""Render the vector figures and compile the checked manuscripts.

Run from the repository root with Python 3.10+, ReportLab, pypdf and pdfLaTeX.
This builder checks the papers, not the lattice-sum certificates.
"""

import argparse
import hashlib
import re
import shutil
import subprocess

import angles
import figures
from figures import BASE, TMP
from pypdf import PdfReader

PAPERS = {
    "two-site-landscape": (figures.primary, 23, "TWO-SITE LANDSCAPE"),
    "angular-switching": (angles.angular, 26, "ANGULAR SWITCHING"),
}
OUTPUT = BASE / "output" / "pdf"
REPO = "https://github.com/SHIN09-git/lj-two-site-phase-diagram"


def audit(file, pages, header):
    reader = PdfReader(file, strict=True)
    if len(reader.pages) != pages or reader.metadata.author != "SHIN09-git":
        raise ValueError(f"Unexpected pagination or metadata in {file}")
    urls = set()
    destinations = reader.named_destinations
    for num, page in enumerate(reader.pages, 1):
        s = page.extract_text()
        if header not in s or "??" in s or len(s) < 450:
            raise ValueError(f"Check text on page {num} in {file}")
        for ref in page.get("/Annots", []):
            action = ref.get_object().get("/A", {})
            if action.get("/S") == "/GoTo" and action["/D"] not in destinations:
                raise ValueError(f"Invalid internal reference {action} on page {num}")
            url = action.get("/URI")
            if url:
                if not url.startswith("https://"):
                    raise ValueError(f"Unexpected link {url}")
                urls.add(url)
    for url in urls:
        if url.startswith(REPO + "/blob/"):
            sha, name = url[len(REPO + "/blob/") :].split("/", 1)
            if not re.fullmatch("[0-9a-f]{40}", sha) or not (BASE / name).is_file():
                raise ValueError(f"Check link {url}")
    if not any(url.startswith(REPO + "/blob/") for url in urls):
        raise ValueError("No certificate links")
    print(f"{file.stem}  pages {pages}, unique links {len(urls)}")


def build(name):
    draw, pages, header = PAPERS[name]
    TMP.mkdir(parents=True, exist_ok=True)
    draw()
    version = subprocess.check_output(["pdflatex", "--version"], cwd=BASE)
    opts = ["--disable-installer"] if b"MiKTeX" in version else []
    cmd = [
        "pdflatex",
        *opts,
        "-interaction=nonstopmode",
        "-halt-on-error",
        "-output-directory=tmp/pdfs",
        f"paper/{name}.tex",
    ]
    for _ in range(3):
        run = subprocess.run(
            cmd, check=False, cwd=BASE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT
        )
        if run.returncode:
            print(run.stdout[-2000:].decode("utf-8", "replace"))
            run.check_returncode()
    log = (TMP / f"{name}.log").read_text(encoding="utf-8", errors="replace")
    warnings = re.findall(
        r"^(?:Overfull|LaTeX Warning|Package hyperref Warning|pdfTeX warning).*",
        log,
        re.MULTILINE,
    )
    if warnings:
        raise RuntimeError("\n".join(warnings))
    pdf = TMP / f"{name}.pdf"
    audit(pdf, pages, header)
    OUTPUT.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(pdf, OUTPUT / pdf.name)
    print("sha256", hashlib.sha256(pdf.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name", nargs="?", choices=["all", *PAPERS], default="all")
    option = parser.parse_args().name
    for name in PAPERS if option == "all" else [option]:
        build(name)
