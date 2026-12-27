"""Offline integrity and privacy checks. Run from the repository root."""

import csv, gzip, hashlib, io, re, zipfile
from pathlib import Path


def scan(name, data):
    if name.endswith((".docx", ".zip")):
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            assert z.testzip() is None
            assert len(z.namelist()) == len(set(z.namelist()))
            for n in z.namelist():
                assert ".." not in n.split("/") and not n.startswith("/")
                scan(n, z.read(n))
            if name.endswith(".zip"):
                review = name == "thesis/Hif1a-local-supplement.zip"
                manifest = "SHA256SUMS.txt" if review else "SHA256SUMS"
                lines = z.read(manifest).decode().splitlines()
                hashes = {line[66:]: line[:64] for line in lines}
                assert len(lines) == len(hashes) == (42 if review else 58) and set(hashes) == set(z.namelist()) - {
                    manifest
                }
                for n, h in hashes.items():
                    assert hashlib.sha256(z.read(n)).hexdigest() == h
        return
    if name.endswith(".gz"):
        data = gzip.decompress(data)
    if name=="docs/index.html":
        import base64
        for panel in ("dispersion","scree","set_hypoxia","set_glycolysis","set_inflammatory_response","volcano_set_hypoxia","volcano_set_glycolysis","volcano_set_inflammatory_response"):
            encoded=base64.b64encode(Path(f"scripts/slides/figures/{panel}.png").read_bytes())
            assert data.count(encoded)==1, panel
            data=data.replace(encoded,b"")
    if not name.endswith((".png", ".jpg", ".jpeg", ".pdf")):
        assert not re.search(
            rb"(?i)[a-z]:[\\/]+users[\\/]|file:/{3}|evidence-roots\.local|BEGIN [A-Z ]*PRIVATE KEY|gh[pousr]_[a-z0-9]{30,}|AKIA[A-Z0-9]{16}",
            data,
        ), name
    if name.endswith(".md"):
        for href in re.findall(r"\]\(([^)]+)\)", data.decode("utf8")):
            if not href.startswith(("https://", "http://", "#")):
                assert (Path(name).parent / href.split("#")[0]).exists(), (name, href)


def audit():
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    files = {s[66:]: s[:64] for s in Path("SHA256SUMS").read_text().splitlines()}
    assert len(files) == len(Path("SHA256SUMS").read_text().splitlines())
    assert all(re.fullmatch("[0-9a-f]{64}", value) for value in files.values())
    actual = set()
    import os

    for folder, dirs, names in os.walk("."):
        if folder == ".":
            dirs[:] = [
                d for d in dirs if d not in (".git", "work", ".venv", "environments")
            ]
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        actual.update((Path(folder) / n).as_posix() for n in names)
    assert actual == set(files) | {"SHA256SUMS"}, actual.symmetric_difference(
        set(files) | {"SHA256SUMS"}
    )
    for name, digest in files.items():
        p = Path(name)
        assert p.resolve().is_relative_to(Path.cwd()) and not p.is_symlink()
        assert p.suffix.lower() not in [
            ".docx",
            ".rds",
            ".bam",
            ".fastq",
            ".sqlite",
            ".exe",
            ".log",
        ]
        data = p.read_bytes()
        assert hashlib.sha256(data).hexdigest() == digest, name
        scan(name, data)
    with gzip.open("data/counts.tsv.gz", "rt") as f:
        header, *counts = csv.reader(f, delimiter="\t")
    samples = list(csv.DictReader(Path("metadata/samples.tsv").open(), delimiter="\t"))
    assert (
        len(header) == 13
        and header[0] == "gene"
        and set(header[1:]) == {s["sample_id"] for s in samples}
    )
    assert len(counts) == len({r[0] for r in counts}) == 40840
    assert all(
        len(r) == 13 and r[0] and all(v.isdecimal() for v in r[1:]) for r in counts
    )
    print(
        "PASS",
        len(files),
        "hashes, relative links, archive checks and count schema",
        flush=True,
    )


if __name__ == "__main__":
    audit()
