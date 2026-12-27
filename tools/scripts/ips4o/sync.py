# Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
# SPDX-License-Identifier: BSD-3-Clause
"""Regenerate the OpenMS ips4o import from the pinned upstream tree."""
from pathlib import Path
import shutil
import subprocess
import tempfile

here = Path(__file__).resolve().parent
dest = here.parents[2] / "src/openms/thirdparty/ips4o"
revision = "1ceaeda624fb098b0be499a26412af1654cdc8e6"
with tempfile.TemporaryDirectory() as tmp:
    tree = Path(tmp)
    def git(*args):
        subprocess.run(["git", *args], cwd=tree, check=True)

    git("init", "-q")
    git("fetch", "--depth=1", "https://github.com/ips4o/ips4o.git", revision)
    git("checkout", "-q", revision, "--", "include", "LICENSE")
    (tree / "include/ips4o/thread_affinity.hpp").unlink()
    git("apply", "--unidiff-zero", str(here / "openms.patch"))
    if (dest / "include").exists():
        shutil.rmtree(dest / "include")
    shutil.copytree(tree / "include", dest / "include")
    shutil.copyfile(tree / "LICENSE", dest / "LICENSE")
    shutil.copyfile(here / "README.OpenMS.md", dest / "README.OpenMS.md")
    (dest / "compat/tbb").mkdir(parents=True, exist_ok=True)
    shutil.copyfile(here / "concurrent_queue.h", dest / "compat/tbb/concurrent_queue.h")
