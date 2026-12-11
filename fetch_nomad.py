"""Download every NOMAD entry for LaCrO3, YCrO3 and CaCrO3 that has forces.

Writes data/nomad/frames.json: one record per entry with its frames
(cell, positions, symbols, DFT forces in eV/Å, energy in eV) and provenance.
"""
import json
import time
import urllib.error
import urllib.request

API = "https://nomad-lab.eu/prod/v1/api/v1/entries"
EV = 1.602176634e-19
REQUIRED = {"run": {"system": {"atoms": {"lattice_vectors": "*", "positions": "*", "labels": "*"}},
                    "calculation": {"energy": {"total": "*"}, "forces": {"total": "*"}, "system_ref": "*"}}}


def post(url, body):
    req = urllib.request.Request(url, data=json.dumps(body).encode(), headers={"Content-Type": "application/json"})
    for wait in (2, 10, 30, 60, None):  # NOMAD rate-limits bursts
        try:
            return json.load(urllib.request.urlopen(req, timeout=120))
        except urllib.error.HTTPError as ex:
            if ex.code not in (429, 502, 503) or wait is None:
                raise
            time.sleep(wait)


out, skipped = [], []
for formula in ("CrLaO3", "CrO3Y", "CaCrO3"):
    entries = post(f"{API}/query", {"query": {"results.material.chemical_formula_reduced": formula},
                                    "pagination": {"page_size": 200}})["data"]
    for e in entries:
        sim = e["results"]["method"].get("simulation", {})
        dft = sim.get("dft", {})
        try:
            run = post(f"{API}/{e['entry_id']}/archive/query", {"required": REQUIRED})["data"]["archive"]["run"][0]
        except Exception as ex:
            skipped.append((e["entry_id"], repr(ex)))
            continue
        systems, frames = run.get("system", []), []
        for i, c in enumerate(run.get("calculation", [])):
            f = c.get("forces", {}).get("total", {}).get("value")
            if not f:
                continue
            ref = c.get("system_ref")
            at = systems[int(ref.rsplit("/", 1)[1]) if ref else min(i, len(systems) - 1)]["atoms"]
            en = c.get("energy", {}).get("total", {}).get("value")
            frames.append({"symbols": at["labels"],
                           "cell": [[x * 1e10 for x in v] for v in at["lattice_vectors"]],
                           "positions": [[x * 1e10 for x in v] for v in at["positions"]],
                           "forces": [[x / EV * 1e-10 for x in v] for v in f],
                           "energy": en / EV if en is not None else None})
        if not frames:
            skipped.append((e["entry_id"], "no forces"))
            continue
        hub = dft.get("hubbard_kanamori_model") or []
        out.append({"formula": formula, "entry_id": e["entry_id"], "upload_id": e["upload_id"],
                    "mainfile": e["mainfile"], "author": e["main_author"]["name"],
                    "datasets": [d.get("dataset_name") for d in e.get("datasets", [])],
                    "space_group": e["results"]["material"].get("symmetry", {}).get("space_group_symbol"),
                    "program": sim.get("program_name"), "xc": sorted(dft.get("xc_functional_names", [])),
                    "hubbard_u_eV": [round((h.get("u_effective") or 0) / EV, 2) for h in hub],
                    "frames": frames})
    print(formula, "entries", len(entries), flush=True)

json.dump(out, open("data/nomad/frames.json", "w"))
json.dump(skipped, open("data/nomad/skipped.json", "w"), indent=1)
print("kept", len(out), "entries,", sum(len(o["frames"]) for o in out), "frames; skipped", len(skipped))
