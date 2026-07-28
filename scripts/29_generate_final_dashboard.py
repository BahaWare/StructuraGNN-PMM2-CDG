#!/usr/bin/env python3
"""Generate the final evidence-first TÜBİTAK dashboard."""
import html
import json
import os

import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(BASE, "results")


def load_json(name):
    with open(os.path.join(RES, name), encoding="utf-8") as handle:
        return json.load(handle)


def main():
    audit = load_json("final_scientific_audit.json")
    locked = load_json("locked_literature_extension_summary.json")
    amenability = load_json("amenability_external_validation_summary.json")
    dynamics = load_json("external_dynamics_triangulation_summary.json")
    candidates = pd.read_csv(
        os.path.join(RES, "locked_prospective_candidate_panel.csv")
    )
    metrics = pd.read_csv(
        os.path.join(RES, "locked_candidate_mechanistic_metrics.csv")
    ).set_index("variant")
    claims = pd.read_csv(os.path.join(RES, "final_claims_registry.csv"))

    candidate_rows = []
    for _, row in candidates.iterrows():
        variant = row["variant"]
        m = metrics.loc[variant]
        candidate_rows.append(f"""
        <tr>
          <td><strong>{html.escape(variant)}</strong></td>
          <td>Kataliz bozukluğu</td>
          <td>{row['confidence']:.3f}</td>
          <td>{m['mg_min_distance_A']:.2f} Å</td>
          <td>{int(m['network_steps_to_catalytic'])}</td>
          <td>Hesaplamalı hipotez; deneysel kanıt değil</td>
        </tr>""")

    claim_rows = []
    for _, row in claims.iterrows():
        claim_rows.append(f"""
        <tr>
          <td>{html.escape(row['claim_id'])}</td>
          <td><span class="tag {html.escape(row['status'])}">{html.escape(row['status'])}</span></td>
          <td>{html.escape(row['claim_tr'])}</td>
          <td>{html.escape(row['metric'])}</td>
          <td>{html.escape(row['allowed_wording'])}</td>
        </tr>""")

    page = f"""<!doctype html>
<html lang="tr">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>PMM2 Mekanizma Atlası — Nihai Bilimsel Dashboard</title>
<style>
:root{{--bg:#08131d;--panel:#102331;--panel2:#152d3d;--text:#eef7fb;--muted:#a9c0cc;
--cyan:#42d6c5;--blue:#55a7ff;--gold:#ffc857;--red:#ff7b72;--green:#65d88a}}
*{{box-sizing:border-box}} body{{margin:0;background:linear-gradient(135deg,#061019,#0d2230);
color:var(--text);font:16px/1.55 Inter,Segoe UI,Arial,sans-serif}}
.wrap{{max-width:1240px;margin:auto;padding:28px}} .hero{{padding:38px;border:1px solid #285064;
border-radius:24px;background:radial-gradient(circle at 90% 10%,#17475a 0,transparent 38%),var(--panel)}}
h1{{font-size:clamp(2rem,5vw,4rem);line-height:1.05;margin:0 0 12px}} h2{{margin-top:0}}
.eyebrow{{color:var(--cyan);font-weight:800;letter-spacing:.12em;text-transform:uppercase}}
.lead{{max-width:900px;color:#d5e7ee;font-size:1.12rem}} .warning{{border-left:4px solid var(--gold);
background:#332b19;padding:14px 18px;border-radius:10px;margin-top:22px}}
.grid{{display:grid;grid-template-columns:repeat(4,1fr);gap:16px;margin:22px 0}}
.metric,.card{{background:var(--panel);border:1px solid #29495a;border-radius:18px;padding:20px}}
.metric b{{display:block;font-size:2rem;color:var(--cyan)}} .metric span,.muted{{color:var(--muted)}}
.two{{display:grid;grid-template-columns:1fr 1fr;gap:18px;margin:18px 0}}
.card img{{width:100%;border-radius:12px;background:white}} table{{width:100%;border-collapse:collapse}}
th,td{{padding:12px 10px;border-bottom:1px solid #29495a;text-align:left;vertical-align:top}}
th{{color:var(--cyan)}} .tag{{display:inline-block;padding:3px 8px;border-radius:999px;background:#25465a;
font-size:.78rem}} .primary_supported,.external_endpoint_supported{{background:#174c35}}
.prospective_hypothesis{{background:#564419}} .negative_control{{background:#47355c}}
.insufficient_evidence{{background:#5b2929}} .status{{color:var(--green);font-weight:800}}
.flow{{display:grid;grid-template-columns:repeat(4,1fr);gap:10px}} .flow div{{background:var(--panel2);
padding:16px;border-radius:14px;border-top:3px solid var(--blue)}} footer{{color:var(--muted);padding:28px 0}}
@media(max-width:900px){{.grid,.two,.flow{{grid-template-columns:1fr}}.wrap{{padding:14px}}}}
</style>
</head>
<body><main class="wrap">
<section class="hero">
  <div class="eyebrow">TÜBİTAK 2204-A · Nihai hesaplamalı sürüm</div>
  <h1>PMM2 varyant mekanizmalarını 3B yapıdan öngören kanıt atlası</h1>
  <p class="lead">Proje, PMM2-CDG varyantlarını beş moleküler mekanizma sınıfına ayırır,
  görülmemiş rezidülerde genellemeyi sınar ve iki yeni kataliz hipotezi üretir.
  Ana sonuç eski GNN veya “kurtarılabilirlik skoru” değil; izlenebilir etiketler,
  rezidü-sızıntısız doğrulama ve dış kanıt denetimidir.</p>
  <div class="warning"><strong>İddia sınırı:</strong> Araştırma amaçlıdır. Klinik tanı,
  tedavi seçimi veya belirli bir farmakoşaperona yanıt öngörüsü değildir.</div>
</section>

<section class="grid">
 <div class="metric"><b>{locked['balanced_accuracy']*100:.1f}%</b><span>Görülmemiş-rezidü dengeli doğruluk</span></div>
 <div class="metric"><b>{locked['locked_test_residues']}</b><span>Eğitimde hiç görülmeyen rezidü</span></div>
 <div class="metric"><b>{amenability['auroc']:.3f}</b><span>Dış deney-platformu AUROC</span></div>
 <div class="metric"><b>2</b><span>Kilitli yeni mekanizma hipotezi</span></div>
</section>

<section class="card">
 <h2>Proje ne çözüyor?</h2>
 <div class="flow">
  <div><strong>1 · Sorun</strong><br>PMM2 missense varyantları aynı hastalığa yol açsa da proteini farklı yollarla bozar.</div>
  <div><strong>2 · Temsil</strong><br>Yerel çözücü erişimi, Mg/ligand uzaklığı, dimer arayüzü ve konformasyonel değişim ölçülür.</div>
  <div><strong>3 · Doğrulama</strong><br>Aynı rezidüdeki değişimler ayrılmaz; model tamamen yeni rezidülerde kilitli olarak sınanır.</div>
  <div><strong>4 · Çıktı</strong><br>Deney için mekanizma sınıfı, güven, belirsizlik ve iki öncelikli aday üretilir.</div>
 </div>
</section>

<section class="two">
 <div class="card">
  <h2>Ana genelleme testi</h2>
  <img src="locked_literature_extension_validation.png" alt="Kilitli görülmemiş rezidü doğrulaması">
  <p><strong>46 varyant / 38 yeni rezidü:</strong> BA {locked['balanced_accuracy']:.3f},
  %95 GA {locked['balanced_accuracy_95ci'][0]:.3f}–{locked['balanced_accuracy_95ci'][1]:.3f},
  macro F1 {locked['macro_f1']:.3f}, p={locked['label_permutation_p']:.5f}.</p>
 </div>
 <div class="card">
  <h2>Dış farmakoşaperon-uygunluk kanıtı</h2>
  <img src="amenability_external_validation.png" alt="Dış deney platformu uygunluk doğrulaması">
  <p><strong>18 varyant:</strong> konformasyonel deplasman AUROC
  {amenability['auroc']:.3f}; bu sonuç deneysel üretilebilirlik/uygunluk içindir,
  bileşik veya klinik yanıt değildir.</p>
 </div>
</section>

<section class="card">
 <h2>Kilitli adaylar</h2>
 <table><thead><tr><th>Varyant</th><th>Hipotez</th><th>Güven</th><th>Mg uzaklığı</th>
 <th>Katalitik rezidüye ağ adımı</th><th>Sınır</th></tr></thead>
 <tbody>{''.join(candidate_rows)}</tbody></table>
</section>

<section class="two">
 <div class="card">
  <h2>Adayların atomik gerekçesi</h2>
  <img src="locked_candidate_mechanistic_analysis.png" alt="Aday mekanistik analiz">
  <p>D12H doğrudan Mg çevresinde yüksek merkezilikli, düşük hareketli bir düğümdür.
  I220V katalitik D217'nin temas komşuluğundadır. Bunlar test edilebilir gerekçelerdir.</p>
 </div>
 <div class="card">
  <h2>Ortogonal dış MD negatif kontrolü</h2>
  <img src="external_dynamics_triangulation.png" alt="Dış MD negatif kontrolü">
  <p>Dynamicasome 2025'in genel 10-ns MD özetleri, beş yerel mekanizmayı yeniden
  üretmedi: BA {dynamics['balanced_accuracy']:.3f}, macro F1 {dynamics['macro_f1']:.3f}.
  Sonuç gizlenmedi; MD eklemenin otomatik iyileşme sağlamadığını gösterir.</p>
 </div>
</section>

<section class="card">
 <h2>İddia ve kanıt sicili</h2>
 <table><thead><tr><th>ID</th><th>Durum</th><th>İddia</th><th>Kanıt</th><th>Kullanılabilecek ifade</th></tr></thead>
 <tbody>{''.join(claim_rows)}</tbody></table>
</section>

<section class="card">
 <h2>Nihai bilimsel durum</h2>
 <p class="status">✓ {html.escape(audit['overall_status'])}</p>
 <p>{audit['audit_checks_passed']}/{audit['audit_checks_total']} otomatik bilimsel
 bütünlük kontrolü geçti. Kalan üç sınır — tam bağımsız deneysel mekanizma etiketi,
 geniş bileşik-varyant yanıt paneli ve adayların biyokimyasal doğrulaması —
 bilgisayarla üretilemeyecek ıslak-laboratuvar kanıtlarıdır.</p>
</section>
<footer>PMM2 Mekanizma Atlası · Dondurulmuş hesaplamalı kanıt paketi · Rastgelelik tohumu 42</footer>
</main></body></html>"""
    with open(os.path.join(RES, "dashboard.html"), "w", encoding="utf-8") as handle:
        handle.write(page)
    print("[ok] Final evidence-first dashboard: results/dashboard.html")


if __name__ == "__main__":
    main()
