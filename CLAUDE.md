# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Portability

New / edited code should be portable to Linux and Windows now, and to macOS later, ask if there is pragmatic motivation to be Linux-only.

## Building

Linux: `make` in the repo root builds the portable binary `bin/palmscan2`, ISA AVX2 (not later), objects in `build-linux/`.

Windows: `src/palmscan2.sln`, Release|x64.

The `Makefile` is maintained by hand. When a `.cpp` file is added to or removed from `src/palmscan2.vcxproj`, update `OBJS` in the `Makefile` to match, and `HDRS` for a `.h` file.

The version string embeds the short git hash and commit date, see `doc/git_hash_howto.md`.

## Testing

Run all tests under WSL, using the Linux binary in `bin/`.

`test_scripts/runme.bash` runs the regression tests on `test_data/` and writes `test_output/`. It covers `-search3d` and `-search_pssms` only. Run it from `test_scripts/`:

```
cd test_scripts
bash runme.bash      # not committed with execute permission
```

`test_output/` is committed so that the effect of a change can be reviewed as a diff, and the intent is that it always reflects the current state of the source. It is therefore always ok to overwrite `test_output/` without asking. After changing anything that affects these commands, rebuild, regenerate and review the diff.

Corollary: if `test_output/` disagrees with a fresh run, the committed files are stale. Do not treat them as the expected result and do not debug towards them. Regenerate, then review the diff.

`*.log` files are not committed because they contain times and dates.

## Permissions

You (Claude) have permission to add, commit and push to the default branch. Do not commit without asking.

## Directories

Write plans to `claude_plans/DESCRIPTIVE_NAME.md`.

C++ source and Visual Studio project files are in `src/`.

Regression test scripts are in `test_scripts/`, other bash scripts in `bash/`, extension `.bash`.

Python scripts in `py/`, extension `.py`.

Write scripts assuming current directory is the script's own directory (`test_scripts/` or `bash/`), so repo paths are `../DIRNAME`.

## Running processes

You may not use more than half the cores on this server unless prompted.
Before launching many processes or a process with many threads, check the current load
on the server and ask if the load is >50%.
