# Windows Shell Rules

This workspace targets **Windows 11 only**. YOU MUST follow these rules in all shell commands.

## Path Separators

- ALWAYS use forward slashes (`/`) in paths passed to Bash, even on Windows. Git Bash, Python, Node, and most CLI tools handle them correctly.
- NEVER use unquoted backslashes in Bash commands -- they are interpreted as escape characters and silently swallowed (e.g., `.venv\scripts\activate` becomes `.venvscriptsactivate`).
- If you must use backslashes (rare), double them: `.venv\\scripts\\activate`
- When constructing paths in Python/Node scripts, use `pathlib.Path` or `path.join()` -- never string concatenation with `\`.

## Null Device

- NEVER redirect to `nul` in Bash commands. On Windows, `nul` is a reserved device name only in CMD -- in Git Bash/MSYS2 it creates a literal file named `nul` that cannot be deleted through normal means.
- IMPORTANT: Use `> /dev/null 2>&1` in Bash commands. Git Bash translates this correctly on Windows.
- In Python scripts, use `subprocess.DEVNULL` or `os.devnull`.

## Avoid Unix-Only Constructs

- `python3` -- on Windows the command is `python`. Scripts should use `python` or `py`.
- `sed -i` (in-place) -- behaves differently across platforms. Prefer Python for text transforms.
- `chmod` -- no-op on Windows. Don't rely on it for permissions.
- `ln -s` -- symlinks require elevated privileges on Windows. Avoid.

## ASCII Only in Code

IMPORTANT: NEVER use non-ASCII characters in Python scripts, shell commands, or any generated code.

- Write `->` not the Unicode arrow
- No emojis in print() or log messages
- Use straight quotes `"` and `'`, never curly quotes
- Use `-` not em dash, `...` not ellipsis character

## Line Endings

- When writing files from Python, use `newline="\n"` in `open()` to ensure LF output.

## Quoting

- ALWAYS double-quote paths that may contain spaces.
