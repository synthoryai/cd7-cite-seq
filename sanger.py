"""Retrieve exact released Stephenson archive from the authors' public mirror."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import file_digest
import json
from pathlib import Path
import shutil
from time import sleep
from urllib.request import Request, urlopen

OUT = Path(__file__).resolve().parent / "work"
SCRATCH = OUT
URL = "https://covid19.cog.sanger.ac.uk/submissions/release1/haniffa21.processed.h5ad"
SIZE = 7187322881
ETAG = '"339e5fe706a9efc6602fbe045ed8cbf0-457"'
ATLAS_MD5 = "add2501947c585ea6b6ef7429e4bd9f2"
PART = 48 * 1024**2


def copy_download(source, output, progress, key):
    """Report absolute positions so a network retry cannot add duplicate bytes."""
    while block := source.read(1024**2):
        output.write(block)
        if progress:
            progress(key, output.tell(), False)


def download(start, progress=None):
    length = min(PART, SIZE - start)
    stop = start + length - 1
    full = SCRATCH / f"sanger-{start:010}.part"
    if full.is_file() and full.stat().st_size == length:
        if progress:
            progress(start, length, True)
        return full
    partial = full.with_suffix(".partial")
    for attempt in range(5):
        try:
            request = Request(
                URL + f"?cd7_range={start}-{stop}",
                headers={
                    "Range": f"bytes={start}-{stop}",
                    "Accept-Encoding": "identity",
                },
            )
            with (
                urlopen(request, timeout=120) as response,
                partial.open("wb") as output,
            ):
                if (
                    response.status != 206
                    or response.headers.get("ETag") != ETAG
                    or response.headers.get("Content-Range")
                    != f"bytes {start}-{stop}/{SIZE}"
                ):
                    raise ValueError(f"Unexpected mirror range metadata at {start}")
                copy_download(response, output, progress, start)
            if partial.stat().st_size != length:
                raise OSError(f"Short mirror range at {start}")
            partial.replace(full)
            return full
        except (OSError, ValueError):
            if attempt == 4:
                raise
            sleep(1 + attempt)
    raise RuntimeError("Unreachable range download state")


def assemble(progress=None):
    asset = SCRATCH / "stephenson-verified-source.h5ad"
    if asset.exists():
        if progress:
            progress(asset.name, asset.stat().st_size, True)
    else:
        starts = list(range(0, SIZE, PART))
        with (
            ThreadPoolExecutor(max_workers=8) as pool,
            asset.with_suffix(".assembling").open("wb") as output,
        ):
            parts = pool.map(lambda start: download(start, progress), starts)
            for i, part in enumerate(parts, start=1):
                with part.open("rb") as source:
                    shutil.copyfileobj(source, output, length=1024**2)
                part.unlink()
                if not progress and (i % 10 == 0 or i == len(starts)):
                    print(
                        f"Verified release ranges assembled: {i}/{len(starts)}",
                        flush=True,
                    )
        asset.with_suffix(".assembling").replace(asset)
    return asset


def verify_asset(asset, quiet=False):
    if asset.stat().st_size != SIZE:
        raise ValueError("Source size differs from archived release")
    with asset.open("rb") as source:
        md5 = file_digest(source, "md5").hexdigest()
    if md5 != ATLAS_MD5:
        raise ValueError(
            f"Author archive checksum differs from published download entry: {md5}"
        )
    with asset.open("rb") as source:
        sha256 = file_digest(source, "sha256").hexdigest()
    receipt = {
        "file": asset.name,
        "bytes": SIZE,
        "md5": md5,
        "sha256": sha256,
        "etag": ETAG,
        "source": URL,
        "checksum_source": "https://www.covid19cellatlas.org/index.patient.html",
    }
    (OUT / "source-receipt.json").write_text(
        json.dumps(receipt, indent=2) + "\n", encoding="utf-8"
    )
    if not quiet:
        print("Verified the official mirror file against the author-published MD5.", flush=True)


def main():
    verify_asset(assemble())


if __name__ == "__main__":
    main()
