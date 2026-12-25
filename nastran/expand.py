"""Turn the short decks into single files, ready for Nastran, and check them against the real runs.

    python nastran/expand.py            write every deck to nastran/expanded/
    python nastran/expand.py --check    only check, write nothing

The decks share one mesh, so in this repository the mesh sits in its own file and each deck pulls it
in with an INCLUDE line. The jobs themselves were run from single files. as_run.sha256 holds the
fingerprint of every deck that was run (comment lines left out), and the expanded decks must match it.
"""
import argparse
import hashlib
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent


def expand(path):
    """The text of a deck with every INCLUDE line replaced by the file it names."""
    out = []
    for line in Path(path).read_text().splitlines():
        found = re.match(r"INCLUDE '(.+)'", line)
        if found:
            out += (Path(path).parent / found.group(1)).read_text().splitlines()
        else:
            out.append(line)
    return "\n".join(out) + "\n"


def fingerprint(text):
    """SHA-256 of the lines Nastran reads: comments, blank lines and trailing spaces are left out."""
    cards = [line.rstrip() for line in text.splitlines() if line.strip() and not line.startswith("$")]
    return hashlib.sha256("\n".join(cards).encode()).hexdigest()


def as_run():
    """{deck: fingerprint} of the decks that were run."""
    rows = (HERE / "as_run.sha256").read_text().split("\n")
    return {name: code for code, name in (row.split() for row in rows if row.strip())}


def main():
    ask = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ask.add_argument("--check", action="store_true", help="only check the fingerprints")
    only_check = ask.parse_args().check
    good = True
    for name, code in as_run().items():
        text = expand(HERE / name)
        same = fingerprint(text) == code
        good &= same
        print(f"{'same as run' if same else 'DIFFERENT':12s} {name}")
        if not only_check:
            target = HERE / "expanded" / Path(name).name
            target.parent.mkdir(exist_ok=True)
            target.write_text(text)
    if not good:
        raise SystemExit("some decks differ from the ones that were run")


if __name__ == "__main__":
    main()
