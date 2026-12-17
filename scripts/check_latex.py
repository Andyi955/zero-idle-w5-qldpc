"""
Rigorous Structural, Cross-Reference, Citation, Asset, and Placeholder Verifier
for arxiv_submission/main.tex + arxiv_submission/references.bib.
"""
import os, re, sys

base = "arxiv_submission"
tex = open(os.path.join(base, "main.tex"), encoding="utf-8").read()
bib = open(os.path.join(base, "references.bib"), encoding="utf-8").read()

errors = []

# 1. Check leftover placeholders & accidental Markdown backticks!
for bad in ["BENCH_", "SAT_PENDING", "TODO", "FIXME", "XXX", "`"]:
    if bad in tex:
        errors.append(f"Leftover placeholder or Markdown backtick found in main.tex: {repr(bad)}")

# 2. Check balanced \begin{...} / \end{...}
stack = []
for m in re.finditer(r"\\(begin|end)\{([^}]+)\}", tex):
    kind, env = m.group(1), m.group(2)
    if kind == "begin":
        stack.append(env)
    else:
        if not stack or stack[-1] != env:
            errors.append(f"Mismatched \\end{{{env}}} (stack top: {stack[-1] if stack else 'EMPTY'})")
        else:
            stack.pop()
if stack:
    errors.append(f"Unclosed environments: {stack}")

# 3. Check brace balance (ignoring escaped \{ and \} and comments)
clean_lines = [re.sub(r"(?<!\\)%.*", "", ln) for ln in tex.splitlines()]
clean = "\n".join(clean_lines)
depth = 0
i = 0
while i < len(clean):
    ch = clean[i]
    if ch == "\\" and i + 1 < len(clean):
        i += 2
        continue
    if ch == "{":
        depth += 1
    elif ch == "}":
        depth -= 1
        if depth < 0:
            errors.append("Negative brace depth detected!")
            break
    i += 1
if depth != 0:
    errors.append(f"Unbalanced curly braces: final depth = {depth}")

# 4. Check all \cite{...} keys exist in references.bib
bib_keys = set(re.findall(r"@\w+\{([^,\s]+),", bib))
cited = set()
for m in re.finditer(r"\\cite\{([^}]+)\}", clean):
    for k in m.group(1).split(","):
        k = k.strip()
        cited.add(k)
        if k not in bib_keys:
            errors.append(f"Missing BibTeX key: {k}")

# 5. Check all \ref{...} / \eqref{...} match a \label{...}
labels = set(re.findall(r"\\label\{([^}]+)\}", clean))
refs = set(re.findall(r"\\(?:eq)?ref\{([^}]+)\}", clean))
for r in sorted(refs):
    if r not in labels:
        errors.append(f"Undefined label referenced: {r}")

# 6. Check all \includegraphics{...} files exist in arxiv_submission/
figs = re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", clean)
for f in figs:
    fp = os.path.join(base, f)
    if not os.path.exists(fp):
        errors.append(f"Missing figure file: {fp}")

print(f"=== LATEX VERIFICATION REPORT ({base}/main.tex) ===")
print(f"  BibTeX keys defined: {len(bib_keys)} | Cited: {len(cited)} | Uncited: {sorted(bib_keys - cited)}")
print(f"  Labels defined:      {len(labels)} | Referenced: {len(refs)}")
print(f"  Figures included:    {figs}")
if errors:
    print("  [FAIL] ERRORS FOUND:")
    for e in errors:
        print("   -", e)
    sys.exit(1)
else:
    print("  [PASS 100%] Zero syntax, brace, environment, citation, label, or figure errors!")
