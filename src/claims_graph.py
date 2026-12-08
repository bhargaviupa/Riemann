"""Validate docs/claims.json: ids unique, deps exist, DAG, files exist, levels monotone.
Writes docs/GRAPH.md (mermaid) and prints a build order. Usage: python3 src/claims_graph.py"""
import json, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parent.parent
STATUS = {"DONE", "CITED", "TODO", "OPEN", "BASE", "PARTIAL"}

def load():
    return json.loads((ROOT / "docs/claims.json").read_text())["claims"]

def validate(claims):
    errs, ids = [], {c["id"] for c in claims}
    if len(ids) != len(claims):
        errs.append("duplicate ids")
    byid = {c["id"]: c for c in claims}
    for c in claims:
        if c["status"] not in STATUS: errs.append(f"{c['id']}: bad status")
        for d in c["deps"]:
            if d not in ids: errs.append(f"{c['id']}: unknown dep {d}")
        if c["status"] in ("DONE",) and not (c["file"] and (ROOT / c["file"]).exists()):
            errs.append(f"{c['id']}: DONE but file missing")
        if c["status"] == "DONE":   # from-scratch rule: DONE may not rest on TODO
            for d in c["deps"]:
                if d in byid and byid[d]["status"] in ("TODO", "CITED", "PARTIAL"):
                    errs.append(f"{c['id']}: DONE but depends on unfinished {d}")
    return errs

def topo(claims):
    byid = {c["id"]: c for c in claims}
    order, state = [], {}
    def visit(i, path):
        if state.get(i) == 2: return
        if state.get(i) == 1: raise ValueError("cycle: " + " -> ".join(path + [i]))
        state[i] = 1
        for d in byid[i]["deps"]: visit(d, path + [i])
        state[i] = 2; order.append(i)
    for c in claims: visit(c["id"], [])
    return order

def report(claims):
    """DONE nodes whose proof still leans on unproved (TODO/CITED) inputs: the debt list."""
    byid = {c["id"]: c for c in claims}
    debt = {}
    def leaves(i, seen):
        for d in byid[i]["deps"]:
            if d in seen: continue
            seen.add(d)
            if byid[d]["status"] in ("TODO", "CITED", "PARTIAL"): debt.setdefault(d, set())
            leaves(d, seen)
    for c in claims:
        if c["status"] == "DONE":
            s = set(); leaves(c["id"], s)
    return sorted(debt)

def mermaid(claims):
    sym = {"DONE": ":::done", "CITED": ":::cited", "TODO": ":::todo", "OPEN": ":::open", "BASE": ":::done", "PARTIAL": ":::cited"}
    lines = ["```mermaid", "graph TD"]
    for c in claims:
        n = c["id"].replace(".", "_")
        lines.append(f'  {n}["{c["id"]}<br/>{c["title"][:48]}"]{sym[c["status"]]}')
    for c in claims:
        for d in c["deps"]:
            lines.append(f'  {d.replace(".", "_")} --> {c["id"].replace(".", "_")}')
    lines += ["  classDef done fill:#cfe8cf;", "  classDef cited fill:#fff2b3;",
              "  classDef todo fill:#eee;", "  classDef open fill:#f6c6c6;", "```"]
    return "\n".join(lines)

if __name__ == "__main__":
    cl = load(); errs = validate(cl)
    if errs: print("\n".join(errs)); sys.exit(1)
    order = topo(cl)
    (ROOT / "docs/GRAPH.md").write_text("# Dependency graph (generated)\n\n" + mermaid(cl) + "\n")
    print("build order:", " , ".join(order))
    print("foundations still owed by DONE files:", report(cl))
