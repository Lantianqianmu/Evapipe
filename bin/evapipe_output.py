"""Publish staged Evapipe output while preserving existing directories."""

from contextlib import contextmanager, nullcontext
import errno
import fcntl
import os
import shutil
import stat


@contextmanager
def directory_lock(path, *, shared=False):
    fd = os.open(path, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(fd, fcntl.LOCK_SH if shared else fcntl.LOCK_EX)
        yield
    finally:
        os.close(fd)


def publish(stage, dest, protected=(), remove=()):
    # Serialize publishers sharing this output parent, including creation of dest.
    with directory_lock(dest.parent):
        if not dest.exists() and not dest.is_symlink():
            os.rename(stage, dest)
            return
        with nullcontext() if dest == dest.parent else directory_lock(dest):
            replace_outputs(stage, dest, protected, remove)


def replace_outputs(stage, dest, protected, remove):
    inputs = {(info.st_dev, info.st_ino) for info in map(os.stat, protected)}
    backup = stage.parent / "backup"
    backup.mkdir()
    outputs = sorted(stage.iterdir())
    # Publish the manifest after its files.
    outputs.sort(key=lambda path: path.name == "manifest.json")
    removals = []
    for name in [*(source.name for source in outputs), *remove]:
        target = dest / name
        try:
            info = target.lstat()
        except FileNotFoundError:
            continue
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"cannot replace non-regular output file: {target}")
        if (info.st_dev, info.st_ino) in inputs:
            raise ValueError(f"output would overwrite an input file: {target}")
        try:
            os.link(target, backup / name)
        except OSError as exc:
            # exFAT and some network mounts cannot create hard links.
            if exc.errno not in (errno.EPERM, errno.EOPNOTSUPP, errno.ENOSYS, errno.EMLINK):
                raise
            shutil.copy2(target, backup / name)
        if name in remove:
            removals.append(target)

    installed = []
    try:
        for source in outputs:
            target = dest / source.name
            os.replace(source, target)
            installed.append(target)
        for target in removals:
            target.unlink()
            installed.append(target)
    except BaseException:
        for target in reversed(installed):
            original = backup / target.name
            if original.exists():
                os.replace(original, target)
            else:
                target.unlink()
        raise
