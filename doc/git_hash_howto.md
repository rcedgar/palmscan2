# Embedding the git hash in the binary

`palmscan2 -version` (and the banner printed by `Version()`) shows the git commit
the binary was built from, e.g.

```
palmscan2 v2.0.912de09 2026-12-02 13:47          clean build
palmscan2 v2.0.912de09-dirty 2026-12-02 13:47    built with uncommitted changes to the source
palmscan2 v2.0.nogit                             built outside a git checkout / git not found
```

The date and time are those of the last commit (committer date, in the time zone
recorded in the commit), not of the build.

## How it works

| File | Role |
|------|------|
| `py/gitver.py` | Gets the hash and date from `git log -1` and the dirty state from `git status`, and writes `src/gitver.h` |
| `src/gitver.h` | Generated, **not versioned** (listed in `.gitignore`). Contains `#define GIT_HASH "..."` and `#define GIT_DATE " YYYY-MM-DD HH:MM"` |
| `src/myutils.cpp` | `#include "gitver.h"` and `const char *GIT_VERSION = GIT_HASH GIT_DATE;` |
| `src/myutils.h` | `extern const char *GIT_VERSION;` |
| `Makefile` | Target `src/gitver.h : FORCE` runs the script on every `make`; only `build-linux/myutils.o` depends on it |
| `src/palmscan2.vcxproj` | Pre-build event `python "$(ProjectDir)..\py\gitver.py" "$(ProjectDir)gitver.h"` in all configurations |

Design points:

- **No infinite regress.** The hash is stored only in `gitver.h`, which git
  ignores. Generating it therefore cannot change the commit hash or make the
  tree dirty.
- **No needless rebuilds.** The script rewrites `gitver.h` only when its
  contents change, so its timestamp, and hence `myutils.o`, is updated only
  when the hash or dirty state changes. `gitver.h` is deliberately not in the
  Makefile's `HDRS` list, which would recompile every object.
- **`-dirty`** considers only tracked files that affect the binary: `src/` and
  `Makefile`. Changes to docs or scripts and untracked files do not make the
  build dirty. `git status` refreshes the index first, so a file whose
  timestamp changed but whose content did not is not reported as dirty.
- **Fallback.** If git is missing or the source is not a git checkout (e.g. a
  tarball), the version is `nogit` and the build still succeeds.
- The dirty flag reflects the working tree *at build time*. Committing
  afterwards does not change an already-built binary; rebuild to get the clean
  hash.

Requirements: `python3` on Linux/macOS, `python` on the Windows PATH for
Visual Studio builds, and git.

## Harmonizing git between Windows, Linux and WSL

The same working directory (`C:\src\palmscan2` = `/mnt/c/src/palmscan2`) may be used by
both Git for Windows and WSL's Linux git. The two disagree about file metadata
unless configured consistently, and any disagreement shows up as spurious
`-dirty` in the version string and modified files in `git status` on one side
only.

### Diagnosing

Run on each side and compare:

```bash
git status --short
git status --porcelain --untracked-files=no -- src Makefile
git diff --summary          # "mode change 100755 => 100644" = file-mode problem
git diff --stat             # files listed with 0 insertions/deletions = mode or EOL problem
git ls-files --eol          # i/ = line endings in repo, w/ = in working tree
git config --show-origin --get-all core.filemode
git config --show-origin --get-all core.autocrlf
```

From WSL you can run Windows git directly as `git.exe` to compare both sides
in one terminal.

### Problem 1: executable bit (`core.filemode`)

Windows has no executable bit. WSL mounts `C:` via drvfs; depending on
`/etc/wsl.conf` mount options (`metadata`, `umask`, `fmask`), files there may
appear executable to Linux, so commits made from WSL record them as mode
`100755`. Git for Windows then sees `100644` and reports every such file as
modified, with no content change.

Fix: tell git to ignore the executable bit. This setting is in `.git/config`,
which is read by **both** Windows git and WSL git, so set it once per clone:

```bash
git config core.filemode false
```

Notes:

- `.git/config` is not versioned. **Every new clone** that is shared between
  Windows and WSL needs this command.
- Git for Windows sets `core.filemode=false` automatically when it creates a
  clone, but a clone made from WSL/Linux gets `true`, which is the case that
  breaks.
- A clone on a native Linux filesystem (e.g. `~/src/palmscan2`, not under `/mnt/`)
  that is only used from Linux should keep the default `core.filemode=true`,
  because there the executable bit is real and meaningful (e.g. for scripts in
  `test_scripts/`).
- Optional cleanup: list files committed as executable with
  `git ls-files -s | grep ^100755` and clear the bit with
  `git update-index --chmod=-x FILE`, then commit. With `core.filemode=false`
  this is cosmetic.

### Problem 2: line endings (`core.autocrlf`)

Default settings differ by platform:

| Platform | Typical setting | Where |
|----------|-----------------|-------|
| Git for Windows | `core.autocrlf=true` (convert LF->CRLF on checkout, CRLF->LF on commit) | system config, `C:/Program Files/Git/etc/gitconfig` |
| Linux / WSL | unset (`false`) or `input` (CRLF->LF on commit only) | `~/.gitconfig` |
| macOS | unset (`false`) | |

When one working directory is shared, the two sides then convert differently,
which can produce spurious modifications and warnings such as
`LF will be replaced by CRLF the next time Git touches it`.

Recommended fix for a shared working directory: override both sides with the
same repo-local value, so neither converts:

```bash
git config core.autocrlf false
```

Like `core.filemode`, this lives in `.git/config`, so it applies to both Windows
and WSL git and must be set per clone.

In addition, the repo has a versioned `.gitattributes` that fixes line endings
regardless of anyone's config (it takes precedence over `core.autocrlf`):

```gitattributes
*            text=auto
*.cpp        text eol=lf
*.h          text eol=lf
*.inc        text eol=lf
*.py         text eol=lf
*.bash       text eol=lf
Makefile     text eol=lf
*.sln        text eol=crlf
*.vcxproj    text eol=crlf
*.vcxproj.filters text eol=crlf
```

All text files are stored with LF in the repository. On checkout, Visual
Studio project files (`.sln`, `.vcxproj`, `.vcxproj.filters`) get CRLF and
everything else gets LF, on every platform. MSVC and Visual Studio handle LF
source files fine. `git ls-files --eol` shows the result per file.

If `.gitattributes` is changed, run `git add --renormalize .` and commit any
files whose stored line endings change.

### Problem 3: index stat cache

Windows git and WSL git record different stat information (inode, timestamps)
in `.git/index`. After switching sides, the first git command refreshes the
index, which can be slow on a large tree but is harmless. It does not cause
false dirtiness: `git status` refreshes before comparing.

### Checklist for a new clone shared by Windows and WSL

```bash
cd /mnt/c/src/palmscan2          # or C:\src\palmscan2 in PowerShell
git config core.filemode false
git config core.autocrlf false
git.exe status --short       # from WSL: Windows git view, should be empty
git status --short           # WSL git view, should be empty
```

If both are empty, Windows and WSL builds show the same hash with no `-dirty`.
