"""Stream independent tar groups through bounded Zstandard parts."""

import hashlib
import io
from pathlib import Path
import subprocess
import tarfile


FORMAT = "ilotss-facets-v1"
DEFAULT_PART_BYTES = 49_000_000_000
BLOCK = 1024 * 1024


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


class _Parts:
    """A tarfile output stream. Close and verify one compressed part at a time."""

    def __init__(self, directory, group, limit, publish):
        self.directory = directory
        self.group = group
        self.limit = limit
        self.publish = publish
        self.encoder = None
        self.parts = []
        self.sha = hashlib.sha256()

    def write(self, data):
        self.sha.update(data)
        view = memoryview(data)
        while view:
            if self.encoder is None:
                self.path = self.directory / f"{self.group}.{len(self.parts):05d}.zst"
                with self.path.open("xb") as target:
                    self.encoder = subprocess.Popen(
                        ["zstd", "-q", "-3", "-T3", "-c"], stdin=subprocess.PIPE, stdout=target
                    )
                self.remaining = self.limit
            n = min(len(view), self.remaining)
            self.encoder.stdin.write(view[:n])
            self.remaining -= n
            view = view[n:]
            if not self.remaining:
                self.finish()
        return len(data)

    def finish(self):
        if self.encoder is None:
            return
        encoder, self.encoder = self.encoder, None
        with encoder:
            encoder.stdin.close()
        if encoder.returncode:
            raise subprocess.CalledProcessError(encoder.returncode, encoder.args)
        part = dict(name=self.path.name, bytes=self.path.stat().st_size, sha256=digest(self.path))
        self.publish(self.path)
        self.path.unlink()
        self.parts.append(part)


def _regular(member):
    if not (member.isfile() or member.isdir()):
        raise ValueError(f"Unexpected link or special file inside product: {member.name}")
    return member


def pack(directory, group, members, limit, publish):
    """Preserve file contents under published names and reject nested external links."""
    stream = _Parts(directory, group, limit, publish)
    try:
        with tarfile.open(fileobj=stream, mode="w|", bufsize=BLOCK, copybufsize=BLOCK) as tar:
            for name, value in sorted(members.items()):
                if isinstance(value, bytes):
                    entry = tarfile.TarInfo(name)
                    entry.size = len(value)
                    tar.addfile(entry, io.BytesIO(value))
                else:
                    source = value.resolve(strict=True)
                    before = source.stat()
                    tar.add(source, arcname=name, filter=_regular)
                    after = source.stat()
                    if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
                        raise RuntimeError(f"Archive input changed while reading: {source}")
        stream.finish()
    finally:
        if stream.encoder is not None:
            with stream.encoder:
                stream.encoder.kill()
    return dict(parts=stream.parts, sha256=stream.sha.hexdigest(), members=sorted(members))


class _Reader:
    """Read ordered, verified parts without staging the whole decoded tar."""

    def __init__(self, chunks):
        self.chunks = chunks
        self.sha = hashlib.sha256()
        self.pending = b""

    def read(self, size):
        if not self.pending:
            self.pending = next(self.chunks, b"")
        block, self.pending = self.pending[:size], self.pending[size:]
        self.sha.update(block)
        return block


def _decode(group, parts, download):
    for number, item in enumerate(parts):
        name = f"{group}.{number:05d}.zst"
        if item["name"] != name:
            raise ValueError(f"Missing or out-of-order part: {name}")
        path = download(name)
        if path.stat().st_size != item["bytes"] or digest(path) != item["sha256"]:
            raise ValueError(f"Invalid archive part: {name}")
        with subprocess.Popen(["zstd", "-qdc", str(path)], stdout=subprocess.PIPE) as decoder:
            while block := decoder.stdout.read(BLOCK):
                yield block
        if decoder.returncode:
            raise subprocess.CalledProcessError(decoder.returncode, decoder.args)
        path.unlink()


def unpack(group, description, download, output):
    """Only restore regular files and directories into an unpublished staging tree."""
    chunks = _decode(group, description["parts"], download)
    stream = _Reader(chunks)
    try:
        with tarfile.open(fileobj=stream, mode="r|", bufsize=BLOCK, copybufsize=BLOCK) as tar:
            for entry in tar:
                _regular(entry)
                name = Path(entry.name)
                if name.is_absolute() or ".." in name.parts or (output / name).exists():
                    raise ValueError(f"Unsafe or duplicate archive member: {name}")
                tar.extract(entry, output, filter="data")
        # tarfile stops at its end marker. Include padding and any remaining parts.
        while stream.read(BLOCK):
            pass
    finally:
        chunks.close()
    if stream.sha.hexdigest() != description["sha256"]:
        raise ValueError(f"Tar checksum mismatch for {group}")
