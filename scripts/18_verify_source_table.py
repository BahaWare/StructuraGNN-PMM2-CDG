#!/usr/bin/env python3
"""Verify the local 41-variant ledger against the public Europe PMC JATS table."""
import os
import re
import urllib.request
import xml.etree.ElementTree as ET
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA, RES = os.path.join(BASE, "data"), os.path.join(BASE, "results")
URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12042452/fullTextXML"
AA3 = {"Ala":"A","Arg":"R","Asn":"N","Asp":"D","Cys":"C","Gln":"Q","Glu":"E","Gly":"G",
       "His":"H","Ile":"I","Leu":"L","Lys":"K","Met":"M","Phe":"F","Pro":"P","Ser":"S",
       "Thr":"T","Trp":"W","Tyr":"Y","Val":"V"}


def normalize(text):
    clean = re.sub(r"\s+", "", text).replace("p.", "")
    match = re.fullmatch(r"([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})", clean)
    if not match:
        raise ValueError(f"Cannot parse source variant: {text!r}")
    a, pos, b = match.groups()
    return f"p.{AA3[a]}{pos}{AA3[b]}"


def main():
    request = urllib.request.Request(URL, headers={"User-Agent":"PMM2-ISEF-reproducibility/1.0"})
    with urllib.request.urlopen(request, timeout=30) as response:
        root = ET.fromstring(response.read())
    target = None
    for table in root.findall(".//table-wrap"):
        label = " ".join(table.itertext())
        if "Forty-one disease-associated variants" in label:
            target = table
            break
    if target is None:
        raise RuntimeError("Source Table 1 not found")
    rows = []
    for tr in target.findall(".//tr"):
        cells = ["".join(cell.itertext()).strip() for cell in list(tr)]
        if cells and cells[0].startswith("p."):
            rows.append({"variant":normalize(cells[0]), "source_classification":cells[2]})
    source = pd.DataFrame(rows)
    local = pd.read_csv(os.path.join(DATA,"pmm2_mechanisms_verified_2025.csv"))
    missing_local = sorted(set(source.variant)-set(local.variant))
    missing_source = sorted(set(local.variant)-set(source.variant))
    report = pd.DataFrame([{"source_rows":len(source),"local_rows":len(local),
                            "missing_local":str(missing_local),"missing_source":str(missing_source),
                            "exact_variant_set_match":not missing_local and not missing_source}])
    report.to_csv(os.path.join(RES,"source_table_live_verification.csv"),index=False)
    if len(source) != 41 or missing_local or missing_source:
        raise RuntimeError(report.to_string(index=False))
    print("[ok] Live JATS verification: exact 41-variant set match")


if __name__ == "__main__": main()
