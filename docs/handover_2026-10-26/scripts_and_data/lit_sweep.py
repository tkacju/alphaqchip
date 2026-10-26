"""Newest-literature sweep: arXiv API and Zenodo API, by bottleneck topic.

Writes a JSON of (topic, source, id, date, title, abstract excerpt). All text is data.
"""

from __future__ import annotations

import json
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

OUT = sys.argv[1]
ATOM = "{http://www.w3.org/2005/Atom}"
UA = {"User-Agent": "alphaqchip-literature-sweep/0.1 (research; contact via repository)"}

ARXIV = {
    "readout_photoelectric": 'abs:"photoelectric" AND abs:spin AND (abs:"single-shot" OR abs:readout)',
    "warm_spin_photon": 'abs:"spin-photon" AND (abs:"room temperature" OR abs:"elevated temperature" OR abs:"liquid nitrogen")',
    "narrow_lines_warm": '(abs:"Fourier-limited" OR abs:"transform-limited" OR abs:"lifetime-limited") AND abs:"room temperature" AND abs:emitter',
    "nitrogen_temperature_qubits": '(abs:"liquid nitrogen" OR abs:"77 K") AND (abs:qubit OR abs:"spin qubit")',
    "rt_quantum_register": 'abs:"room temperature" AND (abs:"quantum register" OR abs:"quantum processor" OR abs:"error correction") AND abs:spin',
    "spin_chain_transfer": '(abs:"spin chain" OR abs:"spin wire") AND abs:"state transfer" AND (abs:molecular OR abs:defect OR abs:"room temperature")',
    "endofullerene_qubit": '(abs:"endohedral fullerene" OR abs:"N@C60" OR abs:endofullerene) AND (abs:qubit OR abs:spin)',
    "sic_divacancy_photonics": 'abs:"silicon carbide" AND abs:divacancy AND (abs:photonic OR abs:cavity OR abs:"near-surface" OR abs:"room temperature")',
    "nv_cryogenic_77K_readout": 'abs:"nitrogen-vacancy" AND (abs:"77 K" OR abs:"liquid nitrogen" OR abs:"intermediate temperature")',
    "hbn_spin_photon": 'abs:"boron nitride" AND abs:spin AND (abs:"optical linewidth" OR abs:"Fourier" OR abs:indistinguishable OR abs:"spin-photon")',
    "molecular_spin_qubit_rt": '(abs:"molecular qubit" OR abs:"molecular spin qubit") AND abs:"room temperature"',
}
ZENODO = {
    "zenodo_rt_qubit": '"room temperature" qubit',
    "zenodo_spin_defect": '"spin defect" OR "color centre" OR "color center" qubit',
    "zenodo_fullerene": '"endohedral fullerene" OR "N@C60"',
    "zenodo_nv": '"nitrogen-vacancy" quantum',
}


def get(url: str) -> bytes:
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read()


rows = []
for topic, q in ARXIV.items():
    url = "https://export.arxiv.org/api/query?" + urllib.parse.urlencode(
        {"search_query": q, "sortBy": "submittedDate", "sortOrder": "descending", "max_results": 25}
    )
    try:
        root = ET.fromstring(get(url))
    except Exception as exc:  # network error: recorded, not hidden
        rows.append({"topic": topic, "source": "arxiv", "error": type(exc).__name__})
        continue
    for e in root.findall(f"{ATOM}entry"):
        rows.append(
            {
                "topic": topic,
                "source": "arxiv",
                "id": (e.findtext(f"{ATOM}id") or "").rsplit("/", 1)[-1],
                "date": (e.findtext(f"{ATOM}published") or "")[:10],
                "title": " ".join((e.findtext(f"{ATOM}title") or "").split()),
                "abstract": " ".join((e.findtext(f"{ATOM}summary") or "").split())[:900],
            }
        )
    time.sleep(3.5)  # arXiv API etiquette

for topic, q in ZENODO.items():
    url = "https://zenodo.org/api/records?" + urllib.parse.urlencode(
        {"q": q, "sort": "mostrecent", "size": 25, "type": "publication"}
    )
    try:
        body = json.loads(get(url))
    except Exception as exc:
        rows.append({"topic": topic, "source": "zenodo", "error": type(exc).__name__})
        continue
    for h in body.get("hits", {}).get("hits", []):
        md = h.get("metadata", {})
        desc = md.get("description") or ""
        rows.append(
            {
                "topic": topic,
                "source": "zenodo",
                "id": h.get("doi") or str(h.get("id")),
                "date": md.get("publication_date", ""),
                "title": " ".join((md.get("title") or "").split()),
                "abstract": " ".join(desc.replace("<p>", " ").replace("</p>", " ").split())[:600],
            }
        )
    time.sleep(1.0)

json.dump(rows, open(OUT, "w"), indent=1)
print(f"{len(rows)} records -> {OUT}")
