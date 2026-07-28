#!/usr/bin/env python3
"""
PMM2-CDG Rescuability Projesi
Adim 00: ClinVar'dan GUNCEL tum PMM2 patojenik missense varyantlarini cek.
(INTERNET GEREKTIRIR -> Colab/yerel makinede kosun. Asistan ortaminda ag kapali.)

NCBI E-utilities (esearch + esummary) kullanir. API anahtari gerekmez ama
NCBI kurallari geregi email + <=3 istek/sn onerilir.

Cikti:
  data/pmm2_clinvar_raw.csv        -> ham ClinVar kayitlari
  data/pmm2_clinvar_missense.csv   -> filtrelenmis missense (p.XnnnY) varyantlar
  data/ground_truth_template.csv   -> mekanizma sinifi ELLE doldurulacak sablon
"""
import os
import re
import time
import json
import urllib.parse
import urllib.request
import csv

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
os.makedirs(DATA, exist_ok=True)

EMAIL = "bahao.gemini@gmail.com"   # <-- NCBI kurallari icin kendi e-postani yaz
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

AA3TO1 = {"Ala":"A","Arg":"R","Asn":"N","Asp":"D","Cys":"C","Gln":"Q","Glu":"E",
          "Gly":"G","His":"H","Ile":"I","Leu":"L","Lys":"K","Met":"M","Phe":"F",
          "Pro":"P","Ser":"S","Thr":"T","Trp":"W","Tyr":"Y","Val":"V"}

# p.Arg141His veya p.R141H yakalar
MISSENSE_RE = re.compile(r"p\.([A-Z][a-z]{2}|[A-Z])(\d+)([A-Z][a-z]{2}|[A-Z])")


def _get(url):
    req = urllib.request.Request(url, headers={"User-Agent": f"PMM2project ({EMAIL})"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read().decode()


def esearch(term, retmax=2000):
    q = urllib.parse.urlencode({
        "db": "clinvar", "term": term, "retmax": retmax,
        "retmode": "json", "email": EMAIL,
    })
    data = json.loads(_get(f"{EUTILS}/esearch.fcgi?{q}"))
    return data["esearchresult"].get("idlist", [])


def esummary(ids):
    out = []
    for i in range(0, len(ids), 200):
        chunk = ids[i:i+200]
        q = urllib.parse.urlencode({
            "db": "clinvar", "id": ",".join(chunk),
            "retmode": "json", "email": EMAIL,
        })
        data = json.loads(_get(f"{EUTILS}/esummary.fcgi?{q}"))
        res = data.get("result", {})
        for uid in res.get("uids", []):
            out.append(res[uid])
        time.sleep(0.4)
    return out


def normalize_aa(a):
    return AA3TO1.get(a, a) if len(a) == 3 else a


def main():
    # PMM2 geninde patojenik/olasi-patojenik varyantlar
    term = '(PMM2[gene]) AND (("clinsig pathogenic"[Properties]) OR ("clinsig likely pathogenic"[Properties]))'
    print(f"[..] ClinVar aramasi: {term}")
    ids = esearch(term)
    print(f"[ok] {len(ids)} kayit bulundu")
    recs = esummary(ids)

    raw_rows, missense = [], []
    for r in recs:
        title = r.get("title", "")
        clinsig = (r.get("clinical_significance", {}) or {}).get("description", "")
        raw_rows.append({"uid": r.get("uid"), "title": title, "clinsig": clinsig})
        m = MISSENSE_RE.search(title)
        if m:
            wt, pos, mut = normalize_aa(m.group(1)), int(m.group(2)), normalize_aa(m.group(3))
            if wt in AA3TO1.values() and mut in AA3TO1.values() and wt != mut:
                missense.append({
                    "variant": f"p.{wt}{pos}{mut}", "wt_aa": wt,
                    "position": pos, "mut_aa": mut,
                    "clinical_significance": clinsig, "title": title,
                })

    # yaz
    with open(os.path.join(DATA, "pmm2_clinvar_raw.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["uid", "title", "clinsig"]); w.writeheader(); w.writerows(raw_rows)
    # tekillestir
    seen, uniq = set(), []
    for v in sorted(missense, key=lambda x: x["position"]):
        if v["variant"] not in seen:
            seen.add(v["variant"]); uniq.append(v)
    with open(os.path.join(DATA, "pmm2_clinvar_missense.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["variant","wt_aa","position","mut_aa","clinical_significance","title"])
        w.writeheader(); w.writerows(uniq)

    # ground-truth sablonu (mekanizma sinifi ELLE doldurulacak)
    with open(os.path.join(DATA, "ground_truth_template.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["variant","position","mechanism_expert","pc_amenable_expert","source_ref"])
        w.writeheader()
        for v in uniq:
            w.writerow({"variant": v["variant"], "position": v["position"],
                        "mechanism_expert": "", "pc_amenable_expert": "",
                        "source_ref": "Briso-Montiano2021_Table? / digerleri"})

    print(f"[ok] {len(uniq)} tekil missense varyant -> data/pmm2_clinvar_missense.csv")
    print(f"[ok] ground-truth sablonu -> data/ground_truth_template.csv (mekanizma sutununu doldur)")
    print("\nSonraki: 01 (birlestir) -> 02 (yapisal ozellik) -> 03 (ΔΔG) -> 05 (siniflandir+dogrula) -> 06 (harita)")


if __name__ == "__main__":
    main()
