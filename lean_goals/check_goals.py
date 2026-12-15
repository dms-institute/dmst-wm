#!/usr/bin/env python3
"""
DMSI Science Lean 4 Goal Checker.
Compiles every *.lean file in lean_goals/, verifies zero compile errors,
counts proved vs open (`sorry`) theorems, and checks that no custom axioms are added.
"""
import re
import subprocess
import sys
from pathlib import Path

GOALS_DIR = Path(__file__).resolve().parent


def check_file(path: Path) -> tuple[bool, int, int]:
    src = path.read_text(encoding="utf-8")
    thms = re.findall(r"^theorem\s+([A-Za-z0-9_']+)", src, flags=re.M)
    # Count theorems whose body contains `sorry`
    blocks = re.split(r"(?=^theorem\s+)", src, flags=re.M)
    open_thms = []
    solved_thms = []
    for blk in blocks:
        m = re.match(r"^theorem\s+([A-Za-z0-9_']+)", blk)
        if not m:
            continue
        name = m.group(1)
        if re.search(r"\b(sorry|admit)\b", blk):
            open_thms.append(name)
        else:
            solved_thms.append(name)

    if re.search(r"^axiom\s+", src, flags=re.M):
        print(f"FAIL {path.name}: custom `axiom` declaration detected!")
        return False, len(solved_thms), len(open_thms)

    proc = subprocess.run(["lean", str(path)], capture_output=True, text=True)
    if proc.returncode != 0:
        print(f"FAIL {path.name}: Lean compile error:\n{proc.stdout}\n{proc.stderr}")
        return False, len(solved_thms), len(open_thms)

    print(
        f"OK   {path.name}: {len(solved_thms)}/{len(thms)} proved, "
        f"{len(open_thms)} open ({', '.join(open_thms) if open_thms else 'all solved!'})"
    )
    return True, len(solved_thms), len(open_thms)


def main() -> None:
    files = sorted(GOALS_DIR.glob("*.lean"))
    if not files:
        print("No .lean goal files found.")
        sys.exit(1)
    all_ok = True
    tot_solved = 0
    tot_open = 0
    for f in files:
        ok, s, o = check_file(f)
        all_ok = all_ok and ok
        tot_solved += s
        tot_open += o
    print(f"\nSUMMARY: {tot_solved}/{tot_solved + tot_open} goals proved ({tot_open} open).")
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
