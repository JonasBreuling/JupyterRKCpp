"""Small helpers for the course notebooks: reading CSV files and printing checks.

All building and running is done with the real commands (g++, cmake, ./build/...),
in the terminal or with ! in a notebook cell.
"""
import os
import pathlib

_local_bin = str(pathlib.Path.home() / ".local" / "bin")  # pip installs cmake/ninja here
if _local_bin not in os.environ["PATH"].split(os.pathsep):
    os.environ["PATH"] = _local_bin + os.pathsep + os.environ["PATH"]


def load_csv(name):
    """Read a CSV file with a header line into a numpy structured array (columns by name)."""
    import numpy as np
    return np.genfromtxt(name, delimiter=",", names=True, dtype=None, encoding="utf-8")


def check(condition, message):
    """Print a green tick or a red cross."""
    print(("✅ " if condition else "❌ ") + message)
    return bool(condition)


_COPY_JS = (
    "var b=this,t=document.getElementById('{id}').innerText;"
    "function ok(){{b.textContent='Copied ✓';setTimeout(function(){{b.textContent='Copy';}},1500);}}"
    "function fallback(){{var r=document.createRange();r.selectNodeContents(document.getElementById('{id}'));"
    "var s=window.getSelection();s.removeAllRanges();s.addRange(r);"
    "try{{if(document.execCommand('copy')){{ok();return;}}}}catch(e){{}}"
    "b.textContent='Selected: press Ctrl+C';}}"
    "if(navigator.clipboard&&navigator.clipboard.writeText){{navigator.clipboard.writeText(t).then(ok,fallback);}}"
    "else{{fallback();}}"
)


def terminal(commands, run=False):
    """Show commands to type in the terminal, with a Copy button.

    The commands are run from the top folder of the project. With run=True (reference solution only)
    they are also executed here, one after the other, stopping at the first error.
    """
    import html
    import subprocess
    import textwrap
    import uuid
    from IPython.display import HTML, display

    text = textwrap.dedent(commands).strip("\n")
    cid = "cmd-" + uuid.uuid4().hex[:10]
    js = _COPY_JS.format(id=cid).replace('"', "&quot;")
    display(HTML(
        '<div style="margin:4px 0">'
        '<div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:3px">'
        '<span style="font-size:85%;color:#666">💻 Terminal (run from the top folder of the project)</span>'
        f'<button style="padding:1px 12px;cursor:pointer" onclick="{js}">Copy</button></div>'
        f'<pre id="{cid}" style="background:#1e1e1e;color:#e6e6e6;padding:10px 12px;'
        f'border-radius:6px;margin:0;white-space:pre;overflow-x:auto">{html.escape(text)}</pre></div>'
    ))
    if run:
        lines = [ln for ln in text.split("\n") if ln.strip() and not ln.lstrip().startswith("#")]
        for ln in lines:
            print("$", ln, flush=True)
            res = subprocess.run(ln, shell=True, executable="/bin/bash",
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            print(res.stdout, end="", flush=True)
            if res.returncode != 0:
                print(f"(exit code {res.returncode})")
                break
