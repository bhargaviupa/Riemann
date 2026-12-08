"""Check docs/timeline.json against claims.json and write docs/TIMELINE.md."""
import json, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parent.parent
ev = json.loads((ROOT / "docs/timeline.json").read_text())["events"]
ids = {c["id"]: c for c in json.loads((ROOT / "docs/claims.json").read_text())["claims"]}

def validate():
    errs = [f"{e['year']} {e['who']}: unknown node {n}" for e in ev for n in e["nodes"] if n not in ids]
    if [e["year"] for e in ev] != sorted(e["year"] for e in ev): errs.append("not chronological")
    return errs

def coverage():
    """claims (levels 1-3) with no historical source yet"""
    used = {n for e in ev for n in e["nodes"]}
    return [i for i, c in ids.items() if c["level"] >= 1 and i not in used]

if __name__ == "__main__":
    e = validate()
    if e: print("\n".join(e)); sys.exit(1)
    out = ["# Timeline (generated from docs/timeline.json)\n",
           "★ = breakthrough. conf M = verify against the paper before citing.\n",
           "| year | who | result | claim nodes (status) | conf |", "|---|---|---|---|---|"]
    for x in ev:
        ns = ", ".join(f"{n} ({ids[n]['status']})" for n in x["nodes"]) or "no node yet"
        out.append(f"| {x['year']} | {x['who']} | {'★ ' if x['breakthrough'] else ''}{x['what']} | {ns} | {x['conf']} |")
    (ROOT / "docs/TIMELINE.md").write_text("\n".join(out) + "\n")
    print("claims without a historical source:", coverage())
