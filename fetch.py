"""Download pinned public data and verify before analysis."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request, urlopen
from hashlib import file_digest
import json, time, struct, zlib
from sanger import assemble, copy_download, verify_asset

ROOT = Path(__file__).resolve().parent
WORK = ROOT / "work"
INDEX = json.loads((ROOT / "inputs.json").read_text())


def digest(p):
    with p.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def verify(p, row):
    if p.stat().st_size != row["bytes"] or digest(p) != row["sha256"]:
        raise ValueError(f"Unexpected data for {p.name}")


def retrieve(args, progress=None):
    target, row = args
    if target.exists():
        verify(target, row)
        if progress:
            progress(target.name, row["bytes"], True)
        return
    tmp = target.with_suffix(".part")
    for i in range(5):
        try:
            url = row.get("uri", row.get("url"))
            headers = {"Accept-Encoding": "identity"}
            span = row.get("byte_range")
            if span:
                headers["Range"] = "bytes=" + span
                url += "&slice=" + span
            with (
                urlopen(Request(url, headers=headers), timeout=200) as response,
                tmp.open("wb") as out,
            ):
                if span and response.status != 206:
                    raise ValueError("Missing range response")
                copy_download(response, out, progress, target.name)
            verify(tmp, row)
            tmp.replace(target)
            return
        except (OSError, ValueError) as e:
            if i == 4:
                raise
            if not progress:
                print("Retrying", target.name, str(e), flush=True)
            time.sleep(2 ** (i + 1))


def require(value, reason):
    if not value:
        raise ValueError(reason)


SOURCE = TEMP = WORK
ENTRY = INDEX["Mule2024_decoded"]["path_in_zip"].encode()


def unpack_mule(expected_hash):
    directory = (SOURCE / "mule-zip-tail.bin").read_bytes()
    pos = directory.index(ENTRY) - 46
    central = struct.unpack_from("<4s6H3I5H2I", directory, pos)
    require(
        central[0] == b"PK\x01\x02"
        and central[7:10] == (720494602, 762513826, 851771360)
        and central[-1] == 2878974,
        "Mulè ZIP central record differs",
    )
    native = TEMP / "mule.h5seurat"
    if native.exists() and digest(native) == expected_hash:
        return native
    transient = native.with_suffix(".part")
    with (
        (SOURCE / "mule-h5seurat.zip-entry").open("rb") as src,
        transient.open("wb") as dst,
    ):
        local = struct.unpack("<I5H3I2H", src.read(30))
        require(local[0] == 0x04034B50 and local[3] == 8, "Wrong ZIP local header")
        require(src.read(local[-2]) == ENTRY, "Wrong ZIP local path")
        src.read(local[-1])
        data = zlib.decompressobj(-15)
        remaining = central[8]
        crc = 0
        while remaining:
            piece = src.read(min(remaining, 2**20))
            require(bool(piece), "Truncated ZIP compressed contents")
            remaining -= len(piece)
            output = data.decompress(piece)
            dst.write(output)
            crc = zlib.crc32(output, crc)
        require(
            data.eof
            and not data.unused_data
            and (crc, dst.tell()) == (central[7], central[9]),
            "Local ZIP data diverge from the publisher directory",
        )
    require(
        digest(transient) == expected_hash,
        "The decoded H5Seurat SHA-256 differs from the frozen record",
    )
    transient.replace(native)
    return native


def fetch(progress=None, on_ready=None):
    WORK.mkdir(exist_ok=True)
    tasks = [
        (WORK / "GSE314416_RAW.tar", INDEX["GEO"]),
        (WORK / "mule-zip-tail.bin", INDEX["Mule2024_ZIP_directory"]),
        (WORK / "mule-h5seurat.zip-entry", INDEX["Mule2024_ZIP_entry"]),
    ]
    tasks.extend((WORK / k, v) for k, v in INDEX.items() if k.startswith("GSE314416_"))
    with ThreadPoolExecutor(3) as pool:
        jobs = [pool.submit(retrieve, t, progress) for t in tasks]
        asset = assemble(progress)
        for future in jobs:
            future.result()
    if on_ready:
        on_ready()
    verify_asset(asset, quiet=bool(progress))
    unpack_mule(INDEX["Mule2024_decoded"]["sha256"])
    verify(WORK / INDEX["Stephenson"]["file"], INDEX["Stephenson"])
    if not progress:
        print("All three public inputs verified.")


if __name__ == "__main__":
    fetch()
