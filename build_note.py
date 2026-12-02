"""Build note.pdf from README.md.

The PDF carries the same text as README.md, except that the "Rerun"
section is replaced by a short pointer to the README, which keeps the
full command list. Needs pandoc and xelatex.

Usage: python build_note.py
"""
import pathlib
import subprocess
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
text = (HERE / "README.md").read_text(encoding="utf-8")
head, marker, _ = text.partition("\n## Rerun\n")
assert marker, "README.md has no Rerun section"
pointer = (
    "\n## Reproducibility\n\n"
    "The command list and dependencies for rerunning every check are in the "
    "`Rerun` section of `README.md` in the archive.\n"
)
with tempfile.TemporaryDirectory() as tmp:
    source = pathlib.Path(tmp) / "note.md"
    source.write_text(head + pointer, encoding="utf-8")
    subprocess.run(
        ["pandoc", str(source), "-o", str(HERE / "note.pdf"), "--pdf-engine=xelatex",
         "--resource-path", str(HERE), "-V", "geometry:margin=0.75in", "-V", "fontsize=10pt",
         "-V", "colorlinks=true"],
        check=True,
    )
print("wrote note.pdf")
