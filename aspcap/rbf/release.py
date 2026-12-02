"""Download released RBF models (a pinned tar on public Google Drive) into a local cache and load them."""

import hashlib
from importlib.resources import files
import json
import os
from pathlib import Path
import shutil
import tarfile

import numpy as np

from .model import SpectralModel


def released_models():
    """Released models: list of catalog entries (id, description, file size, ...)."""
    data = json.loads(files("aspcap").joinpath("data/rbf-model-catalog.json").read_text())
    if data.get("version") != 1:
        raise ValueError("Unsupported RBF model catalog version")
    return data["entries"]


def _entry(identifier):
    for entry in released_models():
        if entry["id"] == identifier:
            return entry
    known = [e["id"] for e in released_models()]
    raise ValueError(f"Unknown RBF model {identifier!r}; known: {known}")


def _cache(directory):
    if directory is not None:
        return Path(directory).expanduser().resolve()
    return Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache")) / "aspcap" / "rbf-models"


def _sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _extract(archive, target):
    """Extract only regular files and directories that stay inside ``target``."""
    target = target.resolve()
    with tarfile.open(archive) as tar:
        members = tar.getmembers()
        for m in members:
            path = (target / m.name).resolve()
            if not (m.isfile() or m.isdir()) or (path != target and target not in path.parents):
                raise ValueError(f"Unsafe archive member: {m.name}")
        tar.extractall(target, members=members)


def model_path(identifier="hge-rbf-v0.1", directory=None, *, progress=True, timeout=60):
    """Local directory of a released model, downloading and verifying it on first use.

    ``directory`` is the cache parent (default ``$XDG_CACHE_HOME/aspcap/rbf-models`` or ``~/.cache/aspcap/rbf-models``).
    The tar is checked against the pinned size and SHA-256 before it is unpacked; later calls work offline.
    """
    entry = _entry(identifier)
    parent = _cache(directory)
    final = parent / entry["directory"]
    if (final / "model.json").exists():
        return final
    parent.mkdir(parents=True, exist_ok=True)
    file = entry["file"]
    if shutil.disk_usage(parent).free < 2.2 * file["size"]:
        raise OSError(f"Not enough space in {parent}: about {2.2 * file['size'] / 1e9:.1f} GB needed")
    part = parent / (file["name"] + ".part")
    from .._google_drive import open_file
    with open_file(file, timeout=timeout) as response, open(part, "wb") as out:
        done, step = 0, 0
        while True:
            block = response.read(1 << 20)
            if not block:
                break
            out.write(block)
            done += len(block)
            if progress and done >= step:
                print(f"{file['name']}: {done / 1e9:.2f} / {file['size'] / 1e9:.2f} GB", flush=True)
                step += 1 << 28
    if part.stat().st_size != file["size"] or _sha256(part) != file["sha256"]:
        part.unlink()
        raise ValueError(f"Downloaded {file['name']} failed the size or SHA-256 check")
    stage = parent / (entry["directory"] + ".partial")
    shutil.rmtree(stage, ignore_errors=True)
    stage.mkdir()
    _extract(part, stage)
    (stage / entry["directory"]).rename(final)
    shutil.rmtree(stage, ignore_errors=True)
    part.unlink()
    return final


def fetch_model(identifier="hge-rbf-v0.1", directory=None, **options):
    """Load a released model, downloading it on first use. ``$ASPCAP_RBF_MODEL`` (a model directory) takes precedence.

    The model's start library (labels for :class:`aspcap.rbf.StartLibrary`) is in ``model.start_labels`` when present.
    """
    path = os.environ.get("ASPCAP_RBF_MODEL")
    path = Path(path).expanduser() if path else model_path(identifier, directory, **options)
    model = SpectralModel.load(path)
    lib = Path(path) / "start_library.csv"
    model.start_labels = np.loadtxt(lib, delimiter=",") if lib.exists() else None
    return model
