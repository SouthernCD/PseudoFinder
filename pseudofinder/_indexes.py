"""Share miniprot indexes across runs with the same reference and index settings."""

import fcntl
import hashlib
import json
import os
from pathlib import Path
from shutil import which


def file_signature(path):
    """Hash the bytes of an input file."""
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


class MiniprotIndexCache:
    def __init__(self, root, genome_sha256, mode, window, step, index_options, run):
        if root is None:
            root = os.environ.get("PSEUDOFINDER_INDEX_CACHE")
        if not root:
            xdg_cache = os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache"
            root = Path(xdg_cache) / "pseudofinder" / "miniprot"
        binary = which("miniprot")
        if binary is None:
            raise FileNotFoundError("miniprot is not on PATH")
        self.options = tuple(index_options)
        self.run = run
        policy = {
            "format": 1,
            "genome_sha256": genome_sha256,
            "miniprot_sha256": file_signature(Path(binary)),
            "index_options": list(self.options),
            "mode": mode,
            "window_bp": window if mode == "windowed" else None,
            "step_bp": step if mode == "windowed" else None,
        }
        signature = hashlib.sha256(json.dumps(policy, sort_keys=True).encode()).hexdigest()
        layout = f"w{window}-s{step}" if mode == "windowed" else "genome"
        self.directory = Path(root).expanduser().resolve() / f"{signature}-{layout}"
        self.directory.mkdir(parents=True, exist_ok=True)
        manifest = self.directory / "index.json"
        with (self.directory / ".lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if manifest.exists():
                if json.loads(manifest.read_text()) != policy:
                    raise ValueError(f"Miniprot cache metadata does not match its signature: {self.directory}")
            else:
                pending = manifest.with_suffix(".partial")
                pending.write_text(json.dumps(policy, indent=2) + "\n")
                pending.replace(manifest)

    def reference(self, name, threads, target=None, write_window=None):
        """Return a ready index, building it once across concurrent processes."""
        index = self.directory / f"{name}.mpi"
        if index.is_file() and index.stat().st_size:
            return index

        with index.with_suffix(".lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if index.is_file() and index.stat().st_size:
                return index
            if write_window is not None:
                target = self.directory / f"{name}.fa"
                if not target.is_file():
                    pending_fasta = target.with_suffix(".fa.partial")
                    write_window(pending_fasta)
                    pending_fasta.replace(target)
            pending_index = index.with_suffix(".partial.mpi")
            pending_index.unlink(missing_ok=True)
            self.run(
                ["miniprot", "-t", str(threads), *self.options, "-d", str(pending_index), str(target)],
                index.with_suffix(".log"), self.directory,
            )
            if not pending_index.is_file() or not pending_index.stat().st_size:
                raise RuntimeError(f"miniprot did not write an index for {target}")
            pending_index.replace(index)
        return index
