#!/usr/bin/env python3
# Generate gitver.h containing:
#   GIT_HASH  short git hash of HEAD, with suffix "-dirty" if tracked source
#             files (src/ and Makefile) have uncommitted changes.
#   GIT_DATE  " YYYY-MM-DD HH:MM" of the last commit (leading space).
# If git is not available, these are "nogit" and "".
# gitver.h is listed in .gitignore so it never affects the dirty state.
# Rewrites the file only if its content changes, to avoid needless rebuilds.
# Usage: gitver.py [output_path]   (default: src/gitver.h)

import os
import subprocess
import sys

repo_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(repo_dir, "src", "gitver.h")

def git(*args):
    return subprocess.check_output(
        ["git"] + list(args),
        cwd=repo_dir, stderr=subprocess.DEVNULL, text=True).strip()

try:
    # Hash has no spaces, so the first space separates it from the date
    githash, date = git("log", "-1", "--abbrev=7", "--format=%h %cd",
        "--date=format:%Y-%m-%d %H:%M").split(" ", 1)
    if git("status", "--porcelain", "--untracked-files=no", "--", "src", "Makefile"):
        githash += "-dirty"
    date = " " + date
except Exception:
    githash = "nogit"
    date = ""

text = '#define GIT_HASH "%s"\n#define GIT_DATE "%s"\n' % (githash, date)

try:
    with open(out) as f:
        if f.read() == text:
            sys.exit(0)
except FileNotFoundError:
    pass

with open(out, "w") as f:
    f.write(text)
