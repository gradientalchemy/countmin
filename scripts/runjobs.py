#!/usr/bin/env python3
"""Run shell commands read from stdin (one per line) with $JOBS parallel workers; stop with an error if any fails."""

import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

cmds = [line.strip() for line in sys.stdin if line.strip()]


def run(c):
    r = subprocess.run(c, shell=True, executable="/bin/bash")
    return c, r.returncode


with ThreadPoolExecutor(int(os.environ.get("JOBS", "4"))) as ex:
    res = list(ex.map(run, cmds))
bad = [c for c, rc in res if rc != 0]
if bad:
    sys.exit("FAILED %d of %d jobs, first: %s" % (len(bad), len(cmds), bad[0]))
