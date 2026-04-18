# Shell and Code Style

This workspace runs under **WSL2 (Ubuntu)**. A prior Windows/Git-Bash setup is no longer supported.

## Python

- Use `python3` for the system interpreter; use `.venv/bin/python` for the project venv.
- Activate the venv with `source .venv/bin/activate` (Linux). Do not reference `.venv/Scripts/activate` (Windows layout).
- Install dependencies with `.venv/bin/pip install -r requirements.txt`.

## Paths

- Use forward slashes (`/`) in all shell commands and Python code.
- Use `pathlib.Path` for constructed paths in Python.
- Double-quote any path that may contain spaces.

## Null Device

- Use `> /dev/null 2>&1` in Bash.
- In Python scripts, use `subprocess.DEVNULL` or `os.devnull`.

## ASCII Only in Code

Do not use non-ASCII characters in Python scripts, shell commands, or generated code. This is a portability and review-hygiene rule, not a platform workaround.

- Write `->` not the Unicode arrow.
- No emojis in `print()` or log messages.
- Use straight quotes `"` and `'`.
- Use `-` not em dash, `...` not the ellipsis character.

Math notation in Markdown may use LaTeX (`$\alpha$`, `\mathbb{Z}[i]`), not Unicode math characters.

## Line Endings

When writing files from Python, pass `newline="\n"` to `open()` for explicit LF output.

## Long-Running Scripts

Scripts in `scripts/run_all.py` can take ~20 minutes. Prefer targeted single-script runs when developing. Data outputs (`output/*.npz`) are gitignored and regenerable.
