#!/usr/bin/env python3
"""
PMM2-CDG Rescuability Projesi
Adım 09: Standalone İnteraktif Web Portalı ve Gösterge Paneli (Dashboard) Oluşturucu.

Bu betik:
  1. data/pmm2_variants_with_features.csv ve results/rescuability_map.csv verilerini okur.
  2. competition/ altındaki güncel TR/EN yarışma raporlarını okuyarak HTML'e dönüştürür.
  3. results/gnn_classification_report.txt ve results/structural_interactions_report.md dosyalarını okur.
  4. Türkçe ve İngilizce dil desteği (Language Switcher) entegre edilmiş, tüm biyolojik terimlerin
     gerçek bilimsel halleriyle çevrildiği komple jüri portalını (results/dashboard.html) üretir.
"""
import os
import json
import re
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")

def md_to_html(md_text):
    lines = md_text.split("\n")
    html_lines = []
    in_list = False
    in_code = False
    in_table = False
    table_header = True
    
    for line in lines:
        stripped = line.strip()
        
        # Fenced code block
        if stripped.startswith("```"):
            if in_code:
                html_lines.append("</pre>")
                in_code = False
            else:
                html_lines.append("<pre style='background: rgba(15, 23, 42, 0.6); padding: 1.2rem; border-radius: 8px; font-family: monospace; overflow-x: auto; border: 1px solid var(--border-color); color: #34d399; margin: 1rem 0; font-size: 0.9rem;'>")
                in_code = True
            continue
            
        if in_code:
            html_lines.append(line)
            continue
            
        # Tables
        if stripped.startswith("|"):
            if not in_table:
                html_lines.append("<table style='width: 100%; border-collapse: collapse; margin: 1.5rem 0; border: 1px solid var(--border-color); font-size: 0.95rem;'>")
                in_table = True
                table_header = True
            
            if "---" in stripped:
                continue
                
            parts = [p.strip() for p in stripped.split("|")[1:-1]]
            if table_header:
                html_lines.append("<tr style='background: #111827;'>")
                for p in parts:
                    html_lines.append(f"<th style='padding: 0.8rem; border: 1px solid var(--border-color); font-weight: 700; color: #fff;'>{p}</th>")
                html_lines.append("</tr>")
                table_header = False
            else:
                html_lines.append("<tr>")
                for p in parts:
                    html_lines.append(f"<td style='padding: 0.8rem; border: 1px solid var(--border-color);'>{p}</td>")
                html_lines.append("</tr>")
            continue
        else:
            if in_table:
                html_lines.append("</table>")
                in_table = False

        # Headers
        if stripped.startswith("# "):
            html_lines.append(f"<h1 style='font-size: 2.2rem; font-weight: 800; color: #fff; margin: 2rem 0 1rem 0; background: linear-gradient(to right, #a78bfa, #3b82f6); -webkit-background-clip: text; -webkit-text-fill-color: transparent;'>{stripped[2:]}</h1>")
        elif stripped.startswith("## "):
            html_lines.append(f"<h2 style='font-size: 1.6rem; font-weight: 700; color: #fff; margin: 1.8rem 0 1rem 0; border-bottom: 1px solid var(--border-color); padding-bottom: 0.5rem;'>{stripped[3:]}</h2>")
        elif stripped.startswith("### "):
            html_lines.append(f"<h3 style='font-size: 1.25rem; font-weight: 600; color: #fff; margin: 1.5rem 0 0.8rem 0;'>{stripped[4:]}</h3>")
        elif stripped.startswith("#### "):
            html_lines.append(f"<h4 style='font-size: 1.1rem; font-weight: 600; color: #a78bfa; margin: 1.2rem 0 0.6rem 0;'>{stripped[5:]}</h4>")
            
        # Unordered lists
        elif stripped.startswith("- ") or stripped.startswith("* "):
            if not in_list:
                html_lines.append("<ul style='list-style: square; padding-left: 2rem; margin: 0.8rem 0;'>")
                in_list = True
            content = stripped[2:]
            html_lines.append(f"<li style='margin-bottom: 0.5rem;'>{content}</li>")
        else:
            if in_list:
                html_lines.append("</ul>")
                in_list = False
            
            # Paragraph
            if stripped == "":
                html_lines.append("<br>")
            else:
                html_lines.append(f"<p style='margin-bottom: 1rem; line-height: 1.65; color: #cbd5e1;'>{stripped}</p>")
                
    if in_list:
        html_lines.append("</ul>")
    if in_table:
        html_lines.append("</table>")
        
    html_content = "\n".join(html_lines)
    
    # Process inline bolding: **text**
    html_content = re.sub(r'\*\*(.*?)\*\*', r'<strong>\1</strong>', html_content)
    
    # Process Markdown image embeds: ![caption](path) -> Convert to relative local images
    def replace_img_path(match):
        caption = match.group(1)
        path = match.group(2)
        filename = os.path.basename(path)
        return f"""
        <div style='text-align: center; margin: 2rem 0;'>
            <img src='{filename}' style='max-width:100%; max-height:420px; border-radius:12px; border:1px solid var(--border-color); padding:0.5rem; background:rgba(15,23,42,0.3);'>
            <p style='font-size: 0.85rem; color: var(--text-muted); margin-top: 0.5rem; font-style: italic;'>{caption}</p>
        </div>
        """
        
    html_content = re.sub(r'!\[(.*?)\]\((.*?)\)', replace_img_path, html_content)
    
    # Process Markdown links: [text](path) -> Convert to relative local targets or highlights
    def replace_link(match):
        text = match.group(1)
        path = match.group(2)
        filename = os.path.basename(path)
        if filename.endswith(".html") or filename.endswith(".md"):
            return f"<a href='{filename}' style='color: #a78bfa; text-decoration: underline;' target='_blank'>{text}</a>"
        return f"<span style='color: #a78bfa; font-weight:600;'>{text}</span>"
        
    html_content = re.sub(r'\[(.*?)\]\((.*?)\)', replace_link, html_content)
    
    return html_content

def main():
    feat_path = os.path.join(DATA, "pmm2_variants_with_features.csv")
    map_path = os.path.join(RES, "rescuability_map.csv")
    
    if not os.path.exists(feat_path) or not os.path.exists(map_path):
        print("[hata] Öncelikli varyant verileri bulunamadı.")
        return
        
    df_feat = pd.read_csv(feat_path)
    df_map = pd.read_csv(map_path)
    
    merged = df_map.merge(
        df_feat[["variant", "wt_aa", "mut_aa", "charge_delta", "volume_delta"]],
        on="variant",
        how="left"
    )
    
    merged = merged.fillna({
        "rsa": 1.0,
        "conservation": 0.5,
        "isasa": 0.0,
        "grantham": 0.0,
        "charge_delta": 0.0,
        "volume_delta": 0.0,
        "displacement": 0.0,
        "wt_aa": "-",
        "mut_aa": "-"
    })
    
    records = merged.to_dict(orient="records")
    json_data = json.dumps(records, indent=2)
    
    # --- 1. Türkçe ve İngilizce Raporların Okunması ---
    report_tr_path = os.path.join(BASE, "competition", "COMPETITION_REPORT_TR.md")
    report_en_path = os.path.join(BASE, "competition", "COMPETITION_REPORT_EN.md")
    
    report_tr_html = "<p style='color: var(--text-muted);'>Rapor dosyası bulunamadı.</p>"
    if os.path.exists(report_tr_path):
        with open(report_tr_path, "r", encoding="utf-8") as f:
            report_tr_html = md_to_html(f.read())
            
    report_en_html = "<p style='color: var(--text-muted);'>Report file not found.</p>"
    if os.path.exists(report_en_path):
        with open(report_en_path, "r", encoding="utf-8") as f:
            report_en_html = md_to_html(f.read())
        
    # --- 2. GCN Metrik Raporunun Okunması ---
    class_report_path = os.path.join(RES, "gnn_classification_report.txt")
    class_report_text = "Metrik raporu bulunamadı."
    if os.path.exists(class_report_path):
        with open(class_report_path, "r", encoding="utf-8") as f:
            class_report_text = f.read()
            
    # --- 3. Dimer Bağları Raporunun Okunması ---
    bonds_path = os.path.join(RES, "structural_interactions_report.md")
    bonds_html = "<p style='color: var(--text-muted);'>Dimer bağ raporu bulunamadı.</p>"
    if os.path.exists(bonds_path):
        with open(bonds_path, "r", encoding="utf-8") as f:
            bonds_html = md_to_html(f.read())

    # --- 4. GCN Metriklerini Dinamik Olarak Oku (sabit değer kullanılmaz) ---
    gcn_accuracy_pct = "?"
    gcn_macro_f1 = "?"
    gcn_n_variants = "?"
    if os.path.exists(class_report_path):
        with open(class_report_path, "r", encoding="utf-8") as f:
            for line in f:
                if "Toplam Varyant" in line or "Total Variant" in line:
                    parts = line.strip().split(":")
                    if len(parts) > 1:
                        gcn_n_variants = parts[-1].strip()
                if "accuracy" in line.lower() and "weighted" not in line.lower() and "macro" not in line.lower():
                    for token in line.strip().split():
                        try:
                            val = float(token)
                            if 0.0 < val <= 1.0:
                                gcn_accuracy_pct = str(round(val * 100, 1))
                                break
                        except ValueError:
                            pass
                if "macro avg" in line.lower():
                    parts = line.strip().split()
                    # format: macro avg  prec  rec  f1  support
                    if len(parts) >= 5:
                        try:
                            gcn_macro_f1 = str(round(float(parts[-2]), 2))
                        except (ValueError, IndexError):
                            pass

    html_content = """<!DOCTYPE html>
<html lang="tr">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>StructuraGNN PMM2 - Yapısal Önceliklendirme Portalı</title>
    <!-- Google Fonts -->
    <link href="https://fonts.googleapis.com/css2?family=Outfit:wght@300;400;500;600;700;800&display=swap" rel="stylesheet">
    <!-- Chart.js -->
    <script src="https://cdn.jsdelivr.net/npm/chart.js"></script>
    <style>
        :root {
            --bg-color: #0b0f19;
            --card-bg: rgba(22, 30, 49, 0.7);
            --border-color: rgba(255, 255, 255, 0.08);
            --text-color: #f1f5f9;
            --text-muted: #64748b;
            --primary: #8b5cf6;
            --primary-hover: #7c3aed;
            --primary-glow: rgba(139, 92, 246, 0.25);
            --accent-green: #10b981;
            --accent-orange: #f59e0b;
            --accent-red: #ef4444;
        }

        * {
            box-sizing: border-box;
            margin: 0;
            padding: 0;
            font-family: 'Outfit', sans-serif;
        }

        body {
            background: radial-gradient(circle at top right, #1e1b4b, var(--bg-color));
            color: var(--text-color);
            min-height: 100vh;
            padding: 2rem;
            overflow-x: hidden;
        }

        .container {
            max-width: 1450px;
            margin: 0 auto;
        }

        header {
            display: flex;
            justify-content: space-between;
            align-items: center;
            margin-bottom: 2rem;
            padding-bottom: 1.5rem;
            border-bottom: 1px solid var(--border-color);
        }

        .logo-area h1 {
            font-size: 2.4rem;
            font-weight: 800;
            background: linear-gradient(to right, #a78bfa, #8b5cf6, #3b82f6);
            -webkit-background-clip: text;
            -webkit-text-fill-color: transparent;
            letter-spacing: -0.02em;
        }

        .logo-area p {
            color: var(--text-muted);
            margin-top: 0.3rem;
            font-size: 1rem;
        }

        .header-right {
            display: flex;
            align-items: center;
            gap: 1.5rem;
        }

        /* Language Switcher */
        .lang-btn {
            background: rgba(255, 255, 255, 0.05);
            border: 1px solid var(--border-color);
            color: var(--text-color);
            padding: 0.5rem 1rem;
            border-radius: 8px;
            font-weight: 700;
            cursor: pointer;
            transition: all 0.3s ease;
            font-size: 0.85rem;
        }

        .lang-btn:hover {
            background: var(--primary);
            border-color: var(--primary);
            box-shadow: 0 0 12px var(--primary-glow);
        }

        /* Tab Menu */
        .tab-menu {
            display: flex;
            gap: 0.5rem;
            background: rgba(15, 23, 42, 0.5);
            padding: 0.4rem;
            border-radius: 12px;
            border: 1px solid var(--border-color);
        }

        .tab-btn {
            background: transparent;
            border: none;
            color: var(--text-muted);
            padding: 0.6rem 1.2rem;
            border-radius: 8px;
            font-weight: 600;
            font-size: 0.95rem;
            cursor: pointer;
            transition: all 0.3s ease;
        }

        .tab-btn:hover {
            color: var(--text-color);
            background: rgba(255, 255, 255, 0.05);
        }

        .tab-btn.active {
            background: var(--primary);
            color: #fff;
            box-shadow: 0 4px 12px var(--primary-glow);
        }

        /* Tab Content Section */
        .tab-content {
            display: none;
        }

        .tab-content.active {
            display: block;
        }

        /* Grid Layout */
        .dashboard-grid {
            display: grid;
            grid-template-columns: 2fr 1fr;
            gap: 2rem;
        }

        /* Cards styling */
        .card {
            background: var(--card-bg);
            border: 1px solid var(--border-color);
            border-radius: 18px;
            padding: 1.5rem;
            backdrop-filter: blur(16px);
            box-shadow: 0 8px 32px 0 rgba(0, 0, 0, 0.4);
            transition: transform 0.3s ease, border-color 0.3s ease;
            margin-bottom: 2rem;
        }

        .card:hover {
            border-color: rgba(139, 92, 246, 0.3);
        }

        .card-title {
            font-size: 1.3rem;
            font-weight: 700;
            margin-bottom: 1.2rem;
            color: #f1f5f9;
            display: flex;
            justify-content: space-between;
            align-items: center;
            border-bottom: 1px solid rgba(255,255,255,0.05);
            padding-bottom: 0.6rem;
        }

        /* Search and Controls */
        .controls-row {
            display: flex;
            gap: 1rem;
            margin-bottom: 1.5rem;
        }

        .search-input {
            flex: 1;
            background: rgba(15, 23, 42, 0.6);
            border: 1px solid var(--border-color);
            border-radius: 8px;
            padding: 0.8rem 1.2rem;
            color: var(--text-color);
            font-size: 1rem;
            outline: none;
            transition: border-color 0.3s ease;
        }

        .search-input:focus {
            border-color: var(--primary);
            box-shadow: 0 0 10px var(--primary-glow);
        }

        .filter-select {
            background: rgba(15, 23, 42, 0.6);
            border: 1px solid var(--border-color);
            border-radius: 8px;
            padding: 0.8rem 1.2rem;
            color: var(--text-color);
            font-size: 1rem;
            outline: none;
            cursor: pointer;
        }

        /* Variant Table */
        .table-container {
            max-height: 520px;
            overflow-y: auto;
        }

        table {
            width: 100%;
            border-collapse: collapse;
            text-align: left;
        }

        th {
            padding: 1rem;
            color: var(--text-muted);
            font-weight: 700;
            border-bottom: 2px solid var(--border-color);
            position: sticky;
            top: 0;
            background: #111827;
            z-index: 10;
            font-size: 0.85rem;
            text-transform: uppercase;
            letter-spacing: 0.05em;
        }

        td {
            padding: 1rem;
            border-bottom: 1px solid var(--border-color);
            font-size: 0.95rem;
        }

        tr {
            cursor: pointer;
            transition: background-color 0.2s ease;
        }

        tr:hover {
            background-color: rgba(255, 255, 255, 0.02);
        }

        tr.active-row {
            background-color: rgba(139, 92, 246, 0.12);
            border-left: 4px solid var(--primary);
        }

        /* Badges */
        .badge {
            padding: 0.3rem 0.6rem;
            border-radius: 6px;
            font-size: 0.8rem;
            font-weight: 700;
            display: inline-block;
        }

        .badge-dimer { background: rgba(59, 130, 246, 0.15); color: #60a5fa; border: 1px solid rgba(59, 130, 246, 0.3); }
        .badge-core { background: rgba(239, 68, 68, 0.15); color: #f87171; border: 1px solid rgba(239, 68, 68, 0.3); }
        .badge-cap { background: rgba(245, 158, 11, 0.15); color: #fbbf24; border: 1px solid rgba(245, 158, 11, 0.3); }
        .badge-act { background: rgba(16, 185, 129, 0.15); color: #34d399; border: 1px solid rgba(16, 185, 129, 0.3); }
        .badge-cat { background: rgba(220, 38, 38, 0.2); color: #ff5050; border: 1px solid rgba(220, 38, 38, 0.4); }

        /* Detail Panel */
        .detail-panel {
            display: flex;
            flex-direction: column;
            gap: 1.5rem;
        }

        .stat-grid {
            display: grid;
            grid-template-columns: repeat(2, 1fr);
            gap: 1rem;
        }

        .stat-box {
            background: rgba(15, 23, 42, 0.45);
            border: 1px solid var(--border-color);
            padding: 1rem;
            border-radius: 12px;
        }

        .stat-val {
            font-size: 1.25rem;
            font-weight: 800;
            color: #fff;
            margin-top: 0.3rem;
        }

        .stat-label {
            font-size: 0.8rem;
            color: var(--text-muted);
            text-transform: uppercase;
            letter-spacing: 0.05em;
            font-weight: 600;
        }

        .strategy-box {
            background: linear-gradient(135deg, rgba(139, 92, 246, 0.12), rgba(59, 130, 246, 0.12));
            border: 1px solid rgba(139, 92, 246, 0.25);
            padding: 1.2rem;
            border-radius: 12px;
            margin-top: 1rem;
        }

        .strategy-title {
            font-weight: 700;
            font-size: 1rem;
            color: #c084fc;
            margin-bottom: 0.5rem;
        }

        .score-circle-container {
            display: flex;
            justify-content: center;
            align-items: center;
            margin: 1rem 0;
        }

        .score-circle {
            width: 125px;
            height: 125px;
            border-radius: 50%;
            border: 8px solid rgba(255, 255, 255, 0.04);
            display: flex;
            flex-direction: column;
            justify-content: center;
            align-items: center;
            box-shadow: 0 0 25px rgba(0, 0, 0, 0.3);
            transition: all 0.3s ease;
        }

        .score-circle.high { border-color: var(--accent-green); box-shadow: 0 0 20px rgba(16, 185, 129, 0.25); }
        .score-circle.medium { border-color: var(--accent-orange); box-shadow: 0 0 20px rgba(245, 158, 11, 0.25); }
        .score-circle.low { border-color: var(--accent-red); box-shadow: 0 0 20px rgba(239, 68, 68, 0.25); }

        .score-val {
            font-size: 2.3rem;
            font-weight: 800;
            color: #fff;
            line-height: 1;
        }

        /* Plot Gallery styling */
        .plots-grid {
            display: grid;
            grid-template-columns: repeat(2, 1fr);
            gap: 2rem;
        }

        .plot-card {
            display: flex;
            flex-direction: column;
            align-items: center;
        }

        .plot-card img {
            width: 100%;
            max-height: 400px;
            object-fit: contain;
            border-radius: 12px;
            border: 1px solid var(--border-color);
            background: rgba(15, 23, 42, 0.3);
            padding: 0.5rem;
            margin-top: 0.5rem;
        }

        .plot-desc {
            font-size: 0.9rem;
            color: var(--text-muted);
            margin-top: 0.8rem;
            text-align: center;
            line-height: 1.4;
        }

        /* Info Tab & Report Tab Styling */
        .info-layout {
            line-height: 1.65;
            font-size: 1.05rem;
            max-height: 80vh;
            overflow-y: auto;
            padding: 2.5rem;
        }

        .info-section {
            margin-bottom: 2rem;
        }

        .info-section h3 {
            font-size: 1.3rem;
            margin-bottom: 0.8rem;
            color: #fff;
        }

        .info-list {
            list-style: square;
            padding-left: 2rem;
            margin-top: 0.5rem;
        }

        .info-list li {
            margin-bottom: 0.5rem;
        }

        .report-pre-box {
            background: rgba(15, 23, 42, 0.6);
            padding: 1.2rem;
            border-radius: 8px;
            font-family: monospace;
            overflow-x: auto;
            border: 1px solid var(--border-color);
            color: #34d399;
            margin: 1.5rem 0;
            font-size: 0.9rem;
            white-space: pre-wrap;
            line-height: 1.5;
        }

        /* Custom Scrollbar */
        ::-webkit-scrollbar {
            width: 6px;
        }
        ::-webkit-scrollbar-track {
            background: rgba(0,0,0,0.1);
        }
        ::-webkit-scrollbar-thumb {
            background: rgba(255,255,255,0.08);
            border-radius: 10px;
        }
        ::-webkit-scrollbar-thumb:hover {
            background: rgba(255,255,255,0.18);
        }
    </style>
</head>
<body>

<div class="container">
    <header>
        <div class="logo-area">
            <h1 id="ui-main-title">StructuraGNN PMM2</h1>
            <p id="ui-main-subtitle">3D Grafik Sinir Ağı (GCN) ve Biyofiziksel Modelleme Tabanlı Karar Destek Paneli</p>
        </div>
        
        <div class="header-right">
            <!-- Language switcher button -->
            <button class="lang-btn" id="langToggleBtn" onclick="toggleLanguage()">Language: EN</button>
            
            <!-- Tab menu -->
            <div class="tab-menu">
                <button class="tab-btn active" id="btn-tab-decision" onclick="switchTab('decision-tab', this)">Karar Destek Sistemi</button>
                <button class="tab-btn" id="btn-tab-ml" onclick="switchTab('ml-tab', this)">Yapay Zeka & ML Kıyaslama</button>
                <button class="tab-btn" id="btn-tab-plots" onclick="switchTab('plots-tab', this)">Moleküler Grafik & Analizler</button>
                <button class="tab-btn" id="btn-tab-report" onclick="switchTab('report-tab', this)">Proje Raporu (Tez)</button>
                <button class="tab-btn" id="btn-tab-methodology" onclick="switchTab('methodology-tab', this)">Metodoloji Hakkında</button>
            </div>
        </div>
    </header>

    <!-- TAB 1: KARAR DESTEK SİSTEMİ -->
    <div id="decision-tab" class="tab-content active">
        <div class="dashboard-grid">
            <!-- Sol Kolon: Varyant Arama ve Tablo -->
            <div class="card">
                <div class="card-title" id="ui-search-title">Varyant Arama & Keşif Kütüphanesi</div>
                
                <div class="controls-row">
                    <input type="text" id="searchInput" class="search-input" placeholder="Varyant ara (örn: F119L, D65Y)..." oninput="filterData()">
                    <select id="mechFilter" class="filter-select" onchange="filterData()">
                        <option value="all" id="opt-all-mechs">Tüm Mekanizmalar</option>
                        <!-- Dolgu JS ile yapılacak -->
                    </select>
                </div>

                <div class="table-container">
                    <table>
                        <thead>
                            <tr>
                                <th id="th-variant">Varyant</th>
                                <th id="th-mech">Mekanizma (GCN)</th>
                                <th id="th-rsa">Göreceli Çözücü Erişilebilirliği (RSA)</th>
                                <th id="th-cons">Konservasyon</th>
                                <th id="th-isasa">Arayüz SASA (Å²)</th>
                                <th id="th-rescuability">Hipotez Skoru</th>
                            </tr>
                        </thead>
                        <tbody id="variantTableBody">
                            <!-- JS ile dolacak -->
                        </tbody>
                    </table>
                </div>
            </div>

            <!-- Sağ Kolon: Detay Kartı ve Dağılım Grafiği -->
            <div class="detail-panel">
                <!-- Detay Analiz Kartı -->
                <div class="card" id="detailCard">
                    <div class="card-title" id="ui-detail-title">Seçili Varyant Profil Analizi</div>
                    <div style="text-align: center;" id="detailEmptyState">
                        <p style="color: var(--text-muted); padding: 3rem 0;" id="ui-detail-empty">Detaylı biyofiziksel analizini ve kişiselleştirilmiş tedavi önerisini görüntülemek için soldan bir varyant satırına tıklayın.</p>
                    </div>
                    <div id="detailContent" style="display: none;">
                        <h2 id="detailVariantName" style="font-size: 1.8rem; font-weight: 800; margin-bottom: 0.5rem; text-align: center;">-</h2>
                        
                        <div class="score-circle-container">
                            <div class="score-circle" id="detailScoreCircle">
                                <span class="score-val" id="detailScoreVal">0.00</span>
                                <span style="font-size: 0.65rem; color: var(--text-muted); font-weight: 700;" id="ui-circle-label">KURTARILABİLİRLİK</span>
                            </div>
                        </div>

                        <div class="stat-grid">
                            <div class="stat-box">
                                <div class="stat-label" id="lbl-wt">Doğal AA</div>
                                <div class="stat-val" id="detailWt">-</div>
                            </div>
                            <div class="stat-box">
                                <div class="stat-label" id="lbl-mut">Mutant AA</div>
                                <div class="stat-val" id="detailMut">-</div>
                            </div>
                            <div class="stat-box">
                                <div class="stat-label" id="lbl-grantham">Grantham Skoru</div>
                                <div class="stat-val" id="detailGrantham">0.0</div>
                            </div>
                            <div class="stat-box">
                                <div class="stat-label" id="lbl-charge">Yük Reaksiyonu</div>
                                <div class="stat-val" id="detailCharge">-</div>
                            </div>
                            <div class="stat-box">
                                <div class="stat-label" id="lbl-volume">Hacim Değişimi</div>
                                <div class="stat-val" id="detailVolume">0.0</div>
                            </div>
                            <div class="stat-box">
                                <div class="stat-label" id="lbl-disp">Apo/Bound Deplasman</div>
                                <div class="stat-val" id="detailDisp">0.0 Å</div>
                            </div>
                        </div>

                        <div class="strategy-box">
                            <div class="strategy-title" id="lbl-strategy-title">Önerilen Tedavi ve Kurtarma Stratejisi</div>
                            <p id="detailStrategy" style="font-size: 0.95rem; line-height: 1.5; color: #e2e8f0;">-</p>
                        </div>
                    </div>
                </div>

                <!-- Dağılım Grafiği Kartı -->
                <div class="card">
                    <div class="card-title" id="ui-chart-title">Mekanizma Dağılımı</div>
                    <div style="width: 100%; height: 180px; display: flex; justify-content: center; align-items: center;">
                        <canvas id="distributionChart"></canvas>
                    </div>
                </div>
            </div>
        </div>
    </div>

    <!-- TAB 2: YAPAY ZEKA VE ML KIYASLAMA -->
    <div id="ml-tab" class="tab-content">
        <div class="plots-grid">
            <div class="card plot-card">
                <div class="card-title" id="title-plot-bench">ML Model Benchmarking Kıyaslaması</div>
                <img src="model_benchmarking.png" alt="ML Benchmarking">
                <div class="plot-desc" id="desc-plot-bench">10 gerçek biyofiziksel özellik üzerinde GCN, SVM ve Logistic Regression modellerinin çapraz doğrulama başarı kıyaslaması. Biyofiziksel özelliklerimizin ayırt ediciliğini kanıtlar.</div>
            </div>
            <div class="card plot-card">
                <div class="card-title" id="title-plot-conf">GCN Karışıklık Matrisi (Confusion Matrix)</div>
                <img src="gnn_confusion_matrix.png" alt="Confusion Matrix">
                <div class="plot-desc" id="desc-plot-conf">3-Fold Çapraz Doğrulamada GCN modelimizin sınıflandırma performans analizi. Sınıflar arasındaki doğruluk ve hassasiyeti görselleştirir.</div>
            </div>
            <div class="card plot-card">
                <div class="card-title" id="title-plot-metrics">GCN Sınıflandırma Metrikleri (Classification Report)</div>
                <div style="width:100%; padding: 0.5rem;">
                    <pre class="report-pre-box">{classification_report}</pre>
                </div>
                <div class="plot-desc" id="desc-plot-metrics">GCN modelinin 3-Fold çapraz doğrulamada sınıflar bazındaki Hassasiyet (Precision), Duyarlılık (Recall) ve F1-skor değerleri tablosu.</div>
            </div>
            <div class="card plot-card">
                <div class="card-title" id="title-plot-xai">Açıklanabilir Yapay Zeka (XAI) Isı Haritası</div>
                <img src="feature_class_correlation.png" alt="XAI Heatmap">
                <div class="plot-desc" id="desc-plot-xai">Özellikler ile tahmin edilen mekanizmalar arasındaki keşifsel Pearson ilişkileri. Korelasyon nedensellik veya model doğrulaması değildir.</div>
            </div>
            <div class="card plot-card" style="grid-column: span 2;">
                <div class="card-title" id="title-plot-loss">GCN Eğitim Kayıp Eğrisi (Training Loss)</div>
                <img src="gnn_training_loss.png" alt="Training Loss" style="max-height: 320px;">
                <div class="plot-desc" id="desc-plot-loss">Eğitim kaybının optimizasyon boyunca değişimi. Yakınsama göstergesidir; tek başına aşırı öğrenmenin bulunmadığını kanıtlamaz.</div>
            </div>
        </div>
    </div>

    <!-- TAB 3: MOLEKÜLER GRAFİK VE ANALİZLER -->
    <div id="plots-tab" class="tab-content">
        <div class="plots-grid">
            <div class="card plot-card">
                <div class="card-title" id="title-plot-net">2D Dimer Arayüzü Etkileşim Ağı</div>
                <img src="dimer_interaction_network.png" alt="Dimer Interaction Network">
                <div class="plot-desc" id="desc-plot-net">Chain A ve Chain B zincirleri arasındaki atomik bağlar. Kırmızı çizgiler elektrostatik tuz köprülerini, yeşil kesikli çizgiler hidrojen bağlarını temsil eder.</div>
            </div>
            <div class="card plot-card">
                <div class="card-title" id="title-plot-radar">Kritik Varyant Parmak İzleri (Radar Plot)</div>
                <img src="variant_radar_profiles.png" alt="Variant Radar Chart">
                <div class="plot-desc" id="desc-plot-radar">Seçkin patojenik mutasyonların 6 normalleştirilmiş eksendeki polar biyofiziksel dağılım profili. Hastalık mekanizmalarının farkını anında gösterir.</div>
            </div>
            <div class="card plot-card">
                <div class="card-title" id="title-plot-cov">Rezidü Biyofiziksel Kovaryans Matrisi</div>
                <img src="residue_feature_correlation.png" alt="Residue Feature Covariance">
                <div class="plot-desc" id="desc-plot-cov">PMM2 proteinindeki 242 rezidünün yapısal ve evrimsel özniteliklerinin kendi aralarındaki korelasyon matrisi. Yapısal katlanma kurallarını açıklar.</div>
            </div>
            <div class="card plot-card">
                <div class="card-title" id="title-plot-hot">Patojenik Sıcak Nokta (Hotspot) Dağılımı</div>
                <img src="pathogenic_hotspots.png" alt="Pathogenic Hotspots">
                <div class="plot-desc" id="desc-plot-hot">ClinVar varyantlarının protein dizisi üzerindeki yoğunluk dağılımı. Cap (Kapak) domaininin kritik önemini vurgular.</div>
            </div>
            <div class="card plot-card">
                <div class="card-title" id="title-plot-map">Önceliklendirme Hipotez Haritası</div>
                <img src="rescuability_map.png" alt="Rescuability Map">
                <div class="plot-desc" id="desc-plot-map">Deneysel olarak kalibre edilmemiş yapısal önceliklendirme hipotezlerinin dağılımı.</div>
            </div>
            <div class="card plot-card">
                <div class="card-title" id="title-plot-cluster">Varyant Kümeleme Ağacı (Variant Clustermap)</div>
                <img src="variant_clustering_heatmap.png" alt="Variant Clustermap">
                <div class="plot-desc" id="desc-plot-cluster">Varyantların 10 biyofiziksel özelliğine göre yapılan hiyerarşik kümeleme analizi (Ward Metodu). Mutasyonları benzerliklerine göre gruplara ayırır.</div>
            </div>
            <div class="card plot-card" style="grid-column: span 2;">
                <div class="card-title">Rezidü-Gruplu Ablasyon Doğrulaması</div>
                <img src="rigorous_ablation_validation.png" alt="Grouped ablation validation">
                <div class="plot-desc"><strong>Paylaşım durumu: Needs revision.</strong> Aynı rezidüdeki varyantlar aynı fold içinde tutulmuştur. Kusursuz ikili ayrım dış doğrulama değildir; ground-truth kaynak denetimi ve bağımsız test tamamlanmalıdır.</div>
            </div>
            <div class="card plot-card" style="grid-column: span 2; border: 2px solid #22c55e;">
                <div class="card-title">Ana Sonuç: İzlenebilir Etiketlerle Gruplu Doğrulama</div>
                <img src="verified_model_validation.png" alt="Verified-label grouped validation">
                <div class="plot-desc"><strong>35 varyant / 31 bağımsız rezidü / 5 sınıf.</strong> Yapı-yalnız SVM dengeli doğruluğu 0.668 (%95 GA 0.480-0.833); önceden belirlenmiş yapı+lojistik grup-permütasyon testi p=0.0033. Bu, klinik tahmin değil yapısal mekanizma sinyalidir.</div>
            </div>
            <div class="card plot-card" style="grid-column: span 2; border: 2px solid #f59e0b;">
                <div class="card-title">Geliştirilmiş Mekanizma Modeli: Leave-One-Residue-Out</div>
                <img src="robust_tree_validation.png" alt="Constrained tree ensemble robust validation">
                <div class="plot-desc"><strong>Kısıtlı dengeli Random Forest: dengeli doğruluk 0.820, Macro F1 0.836.</strong> On tekrarlı grup doğrulaması 0.821 ± 0.070; duyarlılık permütasyonu p=0.0050. Model taramadan sonra seçildiği için post-selection iç doğrulamadır ve yeni etiketlerle kilitli tekrar gerektirir.</div>
            </div>
            <div class="card plot-card" style="grid-column: span 2; border: 2px solid #a855f7;">
                <div class="card-title">Somut Çıktı: Kilitli Prospektif Varyant Paneli</div>
                <img src="prospective_candidate_panel.png" alt="Abstention-aware prospective candidate panel">
                <div class="plot-desc"><strong>97 ClinVar varyantından 96'sı skorlandı; bilinen 79 mekanizma rezidüsü çıkarıldı.</strong> Tüm güven, konformal ve dağılım filtrelerini geçen iki yeni mekanizma hipotezi kaldı: p.D12H ve p.I220V → kataliz bozukluğu. Önerilen doğrulama: bazal katalitik aktivite ve farmakoşaperon negatif karşılaştırması.</div>
            </div>
            <div class="card plot-card" style="grid-column: span 2; border: 2px solid #ec4899;">
                <div class="card-title">Adayların Atomik ve Dinamik Mekanizma Kanıtı</div>
                <img src="locked_candidate_mechanistic_analysis.png" alt="Locked candidate atomistic and elastic-network analysis">
                <div class="plot-desc"><strong>p.D12H Mg'ye 1.84 Å, p.I220V 3.89 Å uzaklıkta.</strong> p.D12H temas-ağı merkeziliğinde üst %6.8 içinde; p.I220V katalitik D217'ye tek ağ adımı uzaklıkta. Temas ve elastik normal-mod bulguları kataliz hipotezini destekler, deneysel kanıt değildir.</div>
            </div>
            <div class="card plot-card" style="grid-column: span 2;">
                <div class="card-title">Negatif Sonuç: Hiyerarşik Model Denetimi</div>
                <img src="mechanism_error_and_hierarchy_audit.png" alt="Mechanism error and hierarchy audit">
                <div class="plot-desc">Biyolojik olarak makul iki-aşamalı model dengeli doğruluğu 0.820'den 0.680'e düşürdü ve reddedildi. Cap-folding/dimerization güçlü; catalysis ve linker-2 gelişime açık sınıflardır.</div>
            </div>
            <div class="card plot-card" style="grid-column: span 2; border: 2px solid #14b8a6;">
                <div class="card-title">Mutasyon-Duyarlı Özellik ve Model Kararlılığı Denetimi</div>
                <img src="mutation_aware_model_audit.png" alt="Mutation-aware feature and forest stability audit">
                <div class="plot-desc"><strong>Kararlılık topluluğu LOGO dengeli doğruluk/Macro F1: 0.887/0.887.</strong> Tekrarlı grup ortalaması 0.829 ± 0.074. Mutasyon deltaları ve fiziksel etkileşim terimleri yapı-yalnız modeli geliştirmedi; aday açıklamasında tutulup sınıflandırıcıdan çıkarıldı.</div>
            </div>
            <div class="card plot-card" style="grid-column: span 2; border: 3px solid #22c55e;">
                <div class="card-title">Kilitli Dış Genelleme: 46 Varyant / 38 Yeni Rezidü</div>
                <img src="locked_literature_extension_validation.png" alt="Locked unseen-residue literature extension validation">
                <div class="plot-desc"><strong>Dengeli doğruluk 0.827, %95 GA 0.693-0.922, Macro F1 0.727, p=0.00005.</strong> Model ve eşikler sonuç görülmeden kilitlendi. Test varyantları ve rezidüleri eğitimde yoktu; etiket çerçevesi aynı yapısal literatür ailesini paylaştığı için deneysel bağımsızlık iddia edilmez.</div>
            </div>
            <div class="card plot-card" style="grid-column: span 2; border: 2px solid #38bdf8;">
                <div class="card-title">Dış Doğrulama: Farmakoşaperon Deney Platformuna Uygunluk</div>
                <img src="amenability_external_validation.png" alt="External pharmacochaperone amenability validation">
                <div class="plot-desc"><strong>18 bağımsız deneysel varyant.</strong> Konformasyonel deplasman, 15 uygun varyantı üç üretilemeyen ağır varyanttan AUROC 0.844 (%95 GA 0.600-1.000; 816 tam etiket permütasyonu, p=0.0368) ile ayırdı. Sonlanım klinik yanıt değil deney platformuna uygunluktur.</div>
            </div>
            <div class="card plot-card" style="grid-column: span 2;">
                <div class="card-title">Pilot Hücresel Kurtarma Yanıtı Denetimi</div>
                <img src="external_rescue_validation.png" alt="Published cellular rescue response audit">
                <div class="plot-desc"><strong>4 varyant / 20 bileşik-doz gözlemi.</strong> Keşifsel çok-özellikli ilişki rho=0.80, kesin p=0.333'tür; küçük örneklem nedeniyle yalnız yön gösterici kanıttır.</div>
            </div>
            <div class="card" style="grid-column: span 2; padding: 2rem;">
                <div class="card-title" id="title-bonds-list">Dimer Arayüzü Bağ Bağlantıları Listesi</div>
                <div style="max-height: 400px; overflow-y: auto; padding-right: 0.5rem; font-size: 0.95rem;">
                    {interactions_report}
                </div>
            </div>
        </div>
    </div>

    <!-- TAB 4: PROJE RAPORU (TEZ) -->
    <div id="report-tab" class="tab-content card info-layout">
        <div id="report-lang-tr">{project_report_tr}</div>
        <div id="report-lang-en" style="display:none;">{project_report_en}</div>
    </div>

    <!-- TAB 5: METODOLOJİ HAKKINDA -->
    <div id="methodology-tab" class="tab-content card info-layout">
        <div class="info-section">
            <h3 id="meth-h3-1">Proje Amacı ve Çözülen Problem</h3>
            <p id="meth-p-1">PMM2-CDG, PMM2 enziminin yetersizliğinden kaynaklanan nadir bir glikozilasyon bozukluğudur. Aynı tanıya yol açan missense varyantlar katlanma, dimerleşme veya kataliz gibi farklı mekanizmaları bozabilir; bu nedenle hangi varyantın stabilizasyon deneylerinde önce inceleneceği açık değildir.</p>
            <p id="meth-p-2" style="margin-top: 0.5rem;">Bu proje, kaynak-izlenebilir mekanizma etiketlerini 3B yapı, dimer arayüzü, apo-bound konformasyon değişimi ve evrimsel kısıtlarla birleştirir. Çıktı klinik tedavi önerisi değil; mekanizma sınıflandırması, belirsizlik ve deneysel aday önceliği sunan yeniden üretilebilir bir karar-destek çerçevesidir.</p>
        </div>

        <div class="info-section">
            <h3 id="meth-h3-2">Kullanılan 10 Biyofiziksel ve Evrimsel Öznitelik</h3>
            <ul class="info-list">
                <li id="meth-li-1"><strong>RSA (Göreceli Çözücü Erişilebilirliği)</strong>: Rezidünün proteinin ne kadar içinde (katlanma göbeğinde) veya dışında olduğunu ölçer.</li>
                <li id="meth-li-2"><strong>iSASA (Arayüz Solvent Erişim Alanı Değişimi)</strong>: Rezidünün iki protein birleşirken kapatarak kararlılığa katkıda bulunduğu alanı Å² cinsinden hesaplar.</li>
                <li id="meth-li-3"><strong>Allosterik Deplasman (Å)</strong>: Apo (7O0C) ve Bound (7O1B) 3D çakıştırmasıyla, aktivasyon sırasındaki allosterik loop esnekliğini ölçer.</li>
                <li id="meth-li-4"><strong>Evrimsel Konservasyon Skoru</strong>: 77 PMM2 ortoloğunun dizilim hizalamasından (MSA) elde edilen evrimsel korunma oranını verir.</li>
                <li id="meth-li-5"><strong>Ligand/Arayüz Mesafeleri</strong>: Aktivatör (G16BP) cebine, katalitik Mg iyonuna ve dimerleşme yüzeyine olan atomik mesafeler.</li>
                <li id="meth-li-6"><strong>Biyofiziksel Deltalar</strong>: Grantham evrimsel kimyasal matris skoru, şarj değişimi (Charge Delta) ve sterik yan zincir hacim farkları.</li>
            </ul>
        </div>

        <div class="info-section">
            <h3 id="meth-h3-3">Makine Öğrenmesi Kıyaslama Ayrıntısı</h3>
            <p id="meth-p-3">GCN-delta modeli 26 geçici etiketli varyant üzerinde keşifsel 3-Fold doğrulamayla değerlendirilmiştir. Doğruluk rapor dosyasından dinamik okunur. <strong>Dimerization (n=2), activator-binding (n=2) ve catalysis (n=1) sınıfları güvenilir sınıf düzeyi genelleme için yetersizdir.</strong> Ground-truth kaynak denetimi ve bağımsız doğrulama tamamlanmadan performans dış doğrulama olarak sunulmaz.</p>
        </div>
    </div>
</div>

<script>
    // Python tarafından enjekte edilen gerçek veri seti
    const variantsData = {json_data};

    // Dil seçimi durumu (tr veya en)
    let currentLang = 'tr';

    // Biyolojik Sınıf Çevirileri
    const MECH_MAP_TR = {
        'dimerization': 'Homodimerleşme Arayüzü Bozukluğu',
        'folding-core': 'Katlanma Çekirdeği Kusuru',
        'cap-folding': 'Kapak Domain Katlanma Kusuru',
        'activator-binding': 'Allosterik Aktivatör Bağlanma Kusuru',
        'catalysis': 'Substrat Kataliz Bölgesi Bozukluğu (Kurtarılamaz)',
        'unknown': 'Mekanizma Belirlenemedi'
    };

    const MECH_MAP_EN = {
        'dimerization': 'Homodimerization Interface Defect',
        'folding-core': 'Folding Core Packing Defect',
        'cap-folding': 'Cap Domain Folding Defect',
        'activator-binding': 'Allosteric Activator Binding Defect',
        'catalysis': 'Substrate Catalytic Site Disruption (Unrescuable)',
        'unknown': 'Mechanism Undetermined'
    };

    // Strateji Kelime Çevirileri
    const STRATEGY_TR = {
        "Dimer-arayuzu stabilizatoru (OZGUN ODAK)": "Homodimer Arayüzü Sabitleyici Allosterik Şaperon Tedavisi (ÖZGÜN HEDEF)",
        "Kapak-domain stabilizatoru (PC)": "Kapak Domaini Kararlaştırıcı Farmakolojik Şaperon Tedavisi (PC)",
        "Gomuk cekirdek stabilizatoru (allosterik PC)": "Gömük Çekirdek Stabilizörü (Allosterik PC)",
        "Aktivator-mimetik (G16BP analogu; epalrestat mekanizmasiyla uyumlu)": "Aktivatör Mimetik Tedavisi (G16BP Analoğu; Epalrestat ile Uyumlu)",
        "Kurtarilamaz olabilir (aktif bolge hasari) -> gen/mRNA tedavisi": "Kurtarılamaz Varyant (Aktif Bölge Kataliz Hasarı) ➔ Doğrudan Gen/mRNA Tedavisi Gerekli"
    };

    const STRATEGY_EN = {
        "Dimer-arayuzu stabilizatoru (OZGUN ODAK)": "Homodimer Interface Stabilizing Allosteric Chaperone (PRIMARY DRUG TARGET)",
        "Kapak-domain stabilizatoru (PC)": "Cap Domain Stabilizing Pharmacochaperone Therapy (PC)",
        "Gomuk cekirdek stabilizatoru (allosterik PC)": "Buried Core Stabilizer (Allosteric PC)",
        "Aktivator-mimetik (G16BP analogu; epalrestat mekanizmasiyla uyumlu)": "Activator-Mimetic Therapy (G16BP Analog; Epalrestat-compatible)",
        "Kurtarilamaz olabilir (aktif bolge hasari) -> gen/mRNA tedavisi": "Unrescuable Variant (Active Site Catalytic Disruption) ➔ Direct Gene/mRNA Therapy Required"
    };

    // Statik Dil Sözlüğü
    const TRANSLATIONS = {
        tr: {
            title: "StructuraGNN PMM2",
            subtitle: "3D Grafik Sinir Ağı (GCN) ve Biyofiziksel Modelleme Tabanlı Karar Destek Paneli",
            tab_decision: "Karar Destek Sistemi",
            tab_ml: "Yapay Zeka & ML Kıyaslama",
            tab_plots: "Moleküler Grafik & Analizler",
            tab_report: "Proje Raporu (Tez)",
            tab_methodology: "Metodoloji Hakkında",
            search_title: "Varyant Arama & Keşif Kütüphanesi",
            search_placeholder: "Varyant ara (örn: F119L, D65Y)...",
            filter_all: "Tüm Mekanizmalar",
            th_variant: "Varyant",
            th_mech: "Mekanizma (GCN)",
            th_rsa: "Göreceli Çözücü Erişilebilirliği (RSA)",
            th_cons: "Evrimsel Korunmuşluk",
            th_isasa: "Arayüz SASA (Å²)",
            th_rescuability: "Hipotez Skoru",
            detail_title: "Seçili Varyant Profil Analizi",
            detail_empty: "Detaylı biyofiziksel analizini ve kişiselleştirilmiş tedavi önerisini görüntülemek için soldan bir varyant satırına tıklayın.",
            stat_wt: "Doğal AA",
            stat_mut: "Mutant AA",
            stat_grantham: "Grantham Skoru",
            stat_charge: "Yük Reaksiyonu",
            stat_volume: "Hacim Değişimi",
            stat_disp: "Apo/Bound Deplasman",
            strategy_title: "Önerilen Tedavi ve Kurtarma Stratejisi",
            chart_title: "Mekanizma Dağılımı",
            unresolved: "Düzensiz Döngü",
            neutral: "Nötr (0)",
            positive: "Pozitif (+1)",
            negative: "Negatif (-1)",
            buried: "Gömük",
            exposed: "Yüzeyde",
            circle_label: "KURTARILABİLİRLİK",
            
            // Plot Titles & Descs
            p_bench_t: "ML Model Benchmarking Kıyaslaması",
            p_bench_d: "10 gerçek biyofiziksel özellik üzerinde GCN, SVM ve Logistic Regression modellerinin çapraz doğrulama başarı kıyaslaması. Biyofiziksel özelliklerimizin ayırt ediciliğini kanıtlar.",
            p_conf_t: "GCN Karışıklık Matrisi (Confusion Matrix)",
            p_conf_d: "3-Fold Çapraz Doğrulamada GCN modelimizin sınıflandırma performans analizi. Sınıflar arasındaki doğruluk ve hassasiyeti görselleştirir.",
            p_metrics_t: "GCN Sınıflandırma Metrikleri (Classification Report)",
            p_metrics_d: "GCN modelinin 3-Fold çapraz doğrulamada sınıflar bazındaki Hassasiyet (Precision), Duyarlılık (Recall) ve F1-skor değerleri tablosu.",
            p_xai_t: "Açıklanabilir Yapay Zeka (XAI) Isı Haritası",
            p_xai_d: "Graf Sinir Ağı kararlarının doğrulanması. Özellikler ile predicted mekanizmalar arasındaki Pearson korelasyonu modelin kararlarındaki biyolojik şeffaflığı belgeler.",
            p_loss_t: "GCN Eğitim Kayıp Eğrisi (Training Loss)",
            p_loss_d: "PyTorch eğitimi boyunca kayıp fonksiyonu (Loss) değerinin düşüş eğrisi. Modelin aşırı öğrenme yapmadan kararlı bir şekilde yakınsadığını ispatlar.",
            p_net_t: "2D Dimer Arayüzü Etkileşim Ağı",
            p_net_d: "Chain A ve Chain B zincirleri arasındaki atomik bağlar. Kırmızı çizgiler elektrostatik tuz köprülerini, yeşil kesikli çizgiler hidrojen bağlarını temsil eder.",
            p_radar_t: "Kritik Varyant Parmak İzleri (Radar Plot)",
            p_radar_d: "Seçkin patojenik mutasyonların 6 normalleştirilmiş eksendeki polar biyofiziksel dağılım profili. Hastalık mekanizmalarının farkını anında gösterir.",
            p_cov_t: "Rezidü Biyofiziksel Kovaryans Matrisi",
            p_cov_d: "PMM2 proteinindeki 242 rezidünün yapısal ve evrimsel özniteliklerinin kendi aralarındaki korelasyon matrisi. Yapısal katlanma kurallarını açıklar.",
            p_hot_t: "Patojenik Sıcak Nokta (Hotspot) Dağılımı",
            p_hot_d: "ClinVar varyantlarının protein dizisi üzerindeki yoğunluk dağılımı. Cap (Kapak) domaininin kritik önemini vurgular.",
            p_map_t: "Önceliklendirme Hipotez Haritası",
            p_map_d: "Deneysel olarak kalibre edilmemiş yapısal önceliklendirme hipotezlerinin dağılımı.",
            p_cluster_t: "Varyant Kümeleme Ağacı (Variant Clustermap)",
            p_cluster_d: "Varyantların 10 biyofiziksel özelliğine göre yapılan hiyerarşik kümeleme analizi (Ward Metodu). Mutasyonları benzerliklerine göre gruplara ayırır.",
            bonds_list_t: "Dimer Arayüzü Bağ Bağlantıları Listesi",
            
            // Methodology tab
            m_h1: "Proje Amacı ve Çözülen Problem",
            m_p1: "PMM2-CDG (Kongenital Glikozilasyon Bozukluğu Tip 1a), phosphorous mannomutase 2 (PMM2) Enzimindeki tek nokta mutasyonlarının yol açtığı, tedavisi olmayan nadir bir metabolik hastalıktır. Hekimler hastalarında yeni bir mutasyon keşfettiklerinde, bu varyantın enzim üzerinde katlanma çekirdeğini mi, dimerleşmeyi mi yoksa katalitik aktiviteyi mi bozduğunu hızlıca bilememektedir. Bu durum tedavi seçiminde (farmakoşaperon ilacı veya gen tedavisi eşleştirmesinde) gecikmelere yol açmaktadır.",
            m_p2: "StructuraGNN PMM2 projesi, mutasyonların 3D yapısal, allosterik ve evrimsel koordinatlarını 3D Grafik Sinir Ağları (GCN) ile işleyerek, varyant mekanizmalarını saniyeler içinde tahmin eder ve kişiselleştirilmiş bir kurtarılabilirlik haritası sunar.",
            m_h2: "Kullanılan 10 Biyofiziksel ve Evrimsel Öznitelik",
            m_li1: "<strong>RSA (Göreceli Çözücü Erişilebilirliği)</strong>: Rezidünün proteinin ne kadar içinde (katlanma göbeğinde) veya dışında olduğunu ölçer.",
            m_li2: "<strong>iSASA (Arayüz Solvent Erişim Alanı Değişimi)</strong>: Rezidünün iki protein birleşirken kapatarak kararlılığa katkıda bulunduğu alanı Å² cinsinden hesaplar.",
            m_li3: "<strong>Allosterik Deplasman (Å)</strong>: Apo (7O0C) ve Bound (7O1B) 3D çakıştırmasıyla, aktivasyon sırasındaki allosterik loop esnekliğini ölçer.",
            m_li4: "<strong>Evrimsel Konservasyon Skoru</strong>: 77 PMM2 ortoloğunun dizilim hizalamasından (MSA) elde edilen evrimsel korunma oranını verir.",
            m_li5: "<strong>Ligand/Arayüz Mesafeleri</strong>: Aktivatör (G16BP) cebine, katalitik Mg iyonuna ve dimerleşme yüzeyine olan atomik mesafeler.",
            m_li6: "<strong>Biyofiziksel Deltalar</strong>: Grantham evrimsel kimyasal matris skoru, şarj değişimi (Charge Delta) ve sterik yan zincir hacim farkları.",
            m_h3: "Makine Öğrenmesi Kıyaslama Ayrıntısı",
            m_p3: "GCN-delta modeli 26 geçici etiketli varyant üzerinde keşifsel 3-Fold doğrulamayla değerlendirilmiştir. Doğruluk rapor dosyasından dinamik okunur. <strong>Dimerization (n=2), activator-binding (n=2) ve catalysis (n=1) sınıfları güvenilir sınıf düzeyi genelleme için yetersizdir.</strong> Kaynak denetimi ve bağımsız doğrulama tamamlanmadan performans dış doğrulama olarak sunulmaz."
        },
        en: {
            title: "StructuraGNN PMM2",
            subtitle: "3D Graph Neural Network (GCN) & Biophysical Modeling Decision Support Portal",
            tab_decision: "Decision Support System",
            tab_ml: "AI & ML Benchmarking",
            tab_plots: "Molecular Graphics & Analysis",
            tab_report: "Project Report (Thesis)",
            tab_methodology: "About Methodology",
            search_title: "Variant Search & Discovery Library",
            search_placeholder: "Search variant (e.g., F119L, D65Y)...",
            filter_all: "All Mechanisms",
            th_variant: "Variant",
            th_mech: "Mechanism (GCN)",
            th_rsa: "Relative Solvent Accessibility (RSA)",
            th_cons: "Evolutionary Conservation",
            th_isasa: "Interface SASA (Å²)",
            th_rescuability: "Rescuability",
            detail_title: "Selected Variant Profile Analysis",
            detail_empty: "Click a variant row from the table to view its detailed biophysical analysis and personalized treatment recommendations.",
            stat_wt: "Wild-type AA",
            stat_mut: "Mutant AA",
            stat_grantham: "Grantham Score",
            stat_charge: "Charge Transition",
            stat_volume: "Volume Delta",
            stat_disp: "Apo/Bound Disp.",
            strategy_title: "Recommended Treatment & Rescuing Strategy",
            chart_title: "Mechanism Distribution",
            unresolved: "Disordered Loop",
            neutral: "Neutral (0)",
            positive: "Basic (+1)",
            negative: "Acidic (-1)",
            buried: "Buried",
            exposed: "Exposed",
            circle_label: "RESCUABILITY",
            
            // Plot Titles & Descs
            p_bench_t: "ML Model Benchmarking comparison",
            p_bench_d: "Comparison of 3-Fold Cross-Validation accuracy for GCN, SVM, and Logistic Regression models on the same 10 real biophysical features. Proves our feature distinctiveness.",
            p_conf_t: "GCN Confusion Matrix",
            p_conf_d: "Performance analysis of our 3D GCN model in 3-Fold Cross-Validation. Visualizes the classification precision and recall per class.",
            p_metrics_t: "GCN Classification Report Metrics",
            p_metrics_d: "GCN model Precision, Recall, and F1-score metrics table calculated during cross-validation across all clinical mechanism classes.",
            p_xai_t: "Explainable AI (XAI) Correlation Heatmap",
            p_xai_d: "AI decision validation. Pearson correlations between extracted features and GCN predicted mechanisms, documenting the biological transparency.",
            p_loss_t: "GCN Training Loss Curve",
            p_loss_d: "Validation loss curve during GCN training epochs. Proves that the PyTorch model converges stably without structural overfitting.",
            p_net_t: "2D Dimerization Interface Interaction Network",
            p_net_d: "Inter-chain atomic coordinates contacts map. Red solid lines indicate electrostatic salt bridges, and green dashed lines indicate polar hydrogen bonds.",
            p_radar_t: "Critical Variant Biophysical Fingerprints (Radar Plot)",
            p_radar_d: "Polar spider plot of key clinical mutations across 6 normalized parameters. Highlights the molecular diversity of each disease mechanism.",
            p_cov_t: "Residue Biophysical Covariance Heatmap",
            p_cov_d: "Pairwise Pearson correlation matrix between RSA, conservation, displacement, iSASA, and distance features across all 242 PMM2 residues.",
            p_hot_t: "Pathogenic Mutational Density (Hotspots)",
            p_hot_d: "Sliding-window (15-aa) density map of ClinVar variants along the 246 residue sequence, highlighting cap domain pathogenicity hotspots.",
            p_map_t: "Rescuability Map",
            p_map_d: "Final variant rescuability score distribution mapped against dimerization interface proximity and sequence conservation.",
            p_cluster_t: "Hierarchical Variant Clustermap",
            p_cluster_d: "Variant hierarchical dendrogram based on biophysical similarity (Ward linkage), grouping mutations into distinct clinical phenotypes.",
            bonds_list_t: "Dimerization Interface Chemical Bonds Catalog",
            
            // Methodology tab
            m_h1: "Project Goal and Addressed Problem",
            m_p1: "PMM2-CDG (Congenital Disorder of Glycosylation Type 1a) is a rare, life-threatening metabolic disorder caused by single point mutations in the phosphomannomutase 2 (PMM2) gene. When a clinician detects a novel variant, they cannot easily determine whether it impairs protein core folding, dimerization, or catalytic activity directly. This causes critical delays in selecting chaperone drugs versus gene therapies.",
            m_p2: "The StructuraGNN PMM2 project integrates 3D structural, allosteric, and evolutionary coordinates using Graph Neural Networks (GCN) to classify variant mechanisms in seconds and map personalized rescuability scores.",
            m_h2: "The 10 Structural and Evolutionary Node Features",
            m_li1: "<strong>RSA (Relative Solvent Accessibility)</strong>: Measures whether the residue is buried in the core or exposed on the surface.",
            m_li2: "<strong>iSASA (Interface SASA Change)</strong>: Calculates the surface area (Å²) buried specifically at the homodimerization interface.",
            m_li3: "<strong>Allosteric Displacement (Å)</strong>: Computes C-alpha coordinate shifts between Apo (7O0C) and Bound (7O1B) structures during activation.",
            m_li4: "<strong>Evolutionary Conservation Score</strong>: Quantifies positional conservation across a Multiple Sequence Alignment of 77 orthologs.",
            m_li5: "<strong>Ligand/Interface Distances</strong>: Closest atomic distances to the G16BP pocket, Mg cofactor, and the dimerization interface.",
            m_li6: "<strong>Biophysical Mutation Deltas</strong>: Grantham score, charge deltas, and side-chain steric volume changes.",
            m_h3: "Machine Learning Benchmarking Details",
            m_p3: "Our GCN-delta architecture was evaluated with exploratory 3-fold stratified cross-validation on 26 provisionally labelled variants. Accuracy is read from gnn_classification_report.txt. <strong>Dimerization (n=2), activator-binding (n=2), and catalysis (n=1) cannot support reliable class-level generalisation estimates.</strong> Ground-truth provenance and independent validation remain blocking requirements."
        }
    };

    function toggleLanguage() {
        currentLang = currentLang === 'tr' ? 'en' : 'tr';
        document.getElementById("langToggleBtn").innerText = currentLang === 'tr' ? 'Language: EN' : 'Dil: TR';
        
        applyTranslations();
    }

    function applyTranslations() {
        const t = TRANSLATIONS[currentLang];
        
        // Header
        document.getElementById("ui-main-title").innerText = t.title;
        document.getElementById("ui-main-subtitle").innerText = t.subtitle;
        
        // Tabs
        document.getElementById("btn-tab-decision").innerText = t.tab_decision;
        document.getElementById("btn-tab-ml").innerText = t.tab_ml;
        document.getElementById("btn-tab-plots").innerText = t.tab_plots;
        document.getElementById("btn-tab-report").innerText = t.tab_report;
        document.getElementById("btn-tab-methodology").innerText = t.tab_methodology;
        
        // Search & Table headers
        document.getElementById("ui-search-title").innerText = t.search_title;
        document.getElementById("searchInput").placeholder = t.search_placeholder;
        document.getElementById("opt-all-mechs").innerText = t.filter_all;
        
        document.getElementById("th-variant").innerText = t.th_variant;
        document.getElementById("th-mech").innerText = t.th_mech;
        document.getElementById("th-rsa").innerText = t.th_rsa;
        document.getElementById("th-cons").innerText = t.th_cons;
        document.getElementById("th-isasa").innerText = t.th_isasa;
        document.getElementById("th-rescuability").innerText = t.th_rescuability;
        
        // Detail panel
        document.getElementById("ui-detail-title").innerText = t.detail_title;
        document.getElementById("ui-detail-empty").innerText = t.detail_empty;
        document.getElementById("ui-circle-label").innerText = t.circle_label;
        document.getElementById("lbl-wt").innerText = t.stat_wt;
        document.getElementById("lbl-mut").innerText = t.stat_mut;
        document.getElementById("lbl-grantham").innerText = t.stat_grantham;
        document.getElementById("lbl-charge").innerText = t.stat_charge;
        document.getElementById("lbl-volume").innerText = t.stat_volume;
        document.getElementById("lbl-disp").innerText = t.stat_disp;
        document.getElementById("lbl-strategy-title").innerText = t.strategy_title;
        document.getElementById("ui-chart-title").innerText = t.chart_title;
        
        // Plot tab titles and descriptions
        document.getElementById("title-plot-bench").innerText = t.p_bench_t;
        document.getElementById("desc-plot-bench").innerText = t.p_bench_d;
        document.getElementById("title-plot-conf").innerText = t.p_conf_t;
        document.getElementById("desc-plot-conf").innerText = t.p_conf_d;
        document.getElementById("title-plot-metrics").innerText = t.p_metrics_t;
        document.getElementById("desc-plot-metrics").innerText = t.p_metrics_d;
        document.getElementById("title-plot-xai").innerText = t.p_xai_t;
        document.getElementById("desc-plot-xai").innerText = t.p_xai_d;
        document.getElementById("title-plot-loss").innerText = t.p_loss_t;
        document.getElementById("desc-plot-loss").innerText = t.p_loss_d;
        document.getElementById("title-plot-net").innerText = t.p_net_t;
        document.getElementById("desc-plot-net").innerText = t.p_net_d;
        document.getElementById("title-plot-radar").innerText = t.p_radar_t;
        document.getElementById("desc-plot-radar").innerText = t.p_radar_d;
        document.getElementById("title-plot-cov").innerText = t.p_cov_t;
        document.getElementById("desc-plot-cov").innerText = t.p_cov_d;
        document.getElementById("title-plot-hot").innerText = t.p_hot_t;
        document.getElementById("desc-plot-hot").innerText = t.p_hot_d;
        document.getElementById("title-plot-map").innerText = t.p_map_t;
        document.getElementById("desc-plot-map").innerText = t.p_map_d;
        document.getElementById("title-plot-cluster").innerText = t.p_cluster_t;
        document.getElementById("desc-plot-cluster").innerText = t.p_cluster_d;
        document.getElementById("title-bonds-list").innerText = t.bonds_list_t;
        
        // Methodology Tab
        document.getElementById("meth-h3-1").innerText = t.m_h1;
        document.getElementById("meth-p-1").innerText = t.m_p1;
        document.getElementById("meth-p-2").innerText = t.m_p2;
        document.getElementById("meth-h3-2").innerText = t.m_h2;
        document.getElementById("meth-li-1").innerHTML = t.m_li1;
        document.getElementById("meth-li-2").innerHTML = t.m_li2;
        document.getElementById("meth-li-3").innerHTML = t.m_li3;
        document.getElementById("meth-li-4").innerHTML = t.m_li4;
        document.getElementById("meth-li-5").innerHTML = t.m_li5;
        document.getElementById("meth-li-6").innerHTML = t.m_li6;
        document.getElementById("meth-h3-3").innerText = t.m_h3;
        document.getElementById("meth-p-3").innerText = t.m_p3;
        
        // Report toggle
        if (currentLang === 'tr') {
            document.getElementById("report-lang-tr").style.display = "block";
            document.getElementById("report-lang-en").style.display = "none";
        } else {
            document.getElementById("report-lang-tr").style.display = "none";
            document.getElementById("report-lang-en").style.display = "block";
        }
        
        // Populate mech filter dropdown dynamically
        const filter = document.getElementById("mechFilter");
        const currentSelectVal = filter.value;
        filter.innerHTML = `<option value="all">${t.filter_all}</option>`;
        
        const map = currentLang === 'tr' ? MECH_MAP_TR : MECH_MAP_EN;
        Object.entries(map).forEach(([key, val]) => {
            const opt = document.createElement("option");
            opt.value = key; // Use raw key as value
            opt.innerText = val;
            filter.appendChild(opt);
        });
        filter.value = currentSelectVal || "all";

        // Re-display table and details
        filterData();
        
        // Re-draw chart with translated labels
        try {
            if (typeof Chart !== 'undefined') {
                setupChart();
            }
        } catch (e) {
            console.error("Chart redraw error:", e);
        }
        
        // If a row is active, update details panel text
        if (activeRow) {
            const activeVar = activeRow.cells[0].innerText;
            const item = variantsData.find(d => d.variant === activeVar);
            if (item) selectVariant(item, activeRow);
        }
    }

    function getBadgeClass(mech) {
        // Hem Türkçe hem İngilizce rozetlerini tanı
        if (mech.includes('Dimer') || mech.includes('Dimer')) return 'badge-dimer';
        if (mech.includes('Çekirdek') || mech.includes('Core')) return 'badge-core';
        if (mech.includes('Kapak') || mech.includes('Cap')) return 'badge-cap';
        if (mech.includes('Aktivatör') || mech.includes('Activator')) return 'badge-act';
        if (mech.includes('Katalitik') || mech.includes('Kataliz') || mech.includes('Catalytic') || mech.includes('catalysis')) return 'badge-cat';
        return '';
    }

    function getScoreClass(score) {
        if (score >= 0.8) return 'high';
        if (score >= 0.6) return 'medium';
        return 'low';
    }

    function getChargeVal(aa, lang) {
        if (['K', 'R', 'H'].includes(aa)) return lang === 'tr' ? 'Pozitif (+1)' : 'Basic (+1)';
        if (['D', 'E'].includes(aa)) return lang === 'tr' ? 'Negatif (-1)' : 'Acidic (-1)';
        return lang === 'tr' ? 'Nötr (0)' : 'Neutral (0)';
    }

    function formatRSA(item, lang) {
        const isUnresolved = (item.rsa === 0.0 || item.rsa === 1.0) && item.isasa === 0.0 && item.displacement === 0.0;
        if (isUnresolved) return lang === 'tr' ? 'Düzensiz Döngü' : 'Disordered Loop';
        
        const typeStr = item.rsa < 0.20 ? 
            (lang === 'tr' ? 'Gömük' : 'Buried') : 
            (lang === 'tr' ? 'Yüzeyde' : 'Exposed');
            
        return `${typeStr} (${item.rsa.toFixed(3)})`;
    }

    function formatISASA(item, lang) {
        const isUnresolved = (item.rsa === 0.0 || item.rsa === 1.0) && item.isasa === 0.0 && item.displacement === 0.0;
        if (isUnresolved) return lang === 'tr' ? 'Düzensiz Döngü' : 'Disordered Loop';
        return item.isasa.toFixed(1);
    }

    function displayTable(data) {
        const tbody = document.getElementById("variantTableBody");
        tbody.innerHTML = "";
        
        data.forEach((item, index) => {
            const tr = document.createElement("tr");
            tr.onclick = () => selectVariant(item, tr);
            
            const rsaText = formatRSA(item, currentLang);
            const isasaText = formatISASA(item, currentLang);
            
            // Mekanizmayı seçili dile göre al
            const map = currentLang === 'tr' ? MECH_MAP_TR : MECH_MAP_EN;
            const trMech = map[item.mechanism] || item.mechanism;
            
            tr.innerHTML = `
                <td style="font-weight: 600; color: #fff;">${item.variant}</td>
                <td><span class="badge ${getBadgeClass(trMech)}">${trMech}</span></td>
                <td>${rsaText}</td>
                <td>${item.conservation.toFixed(3)}</td>
                <td>${isasaText}</td>
                <td style="font-weight: bold; color: ${item.rescuability >= 0.8 ? 'var(--accent-green)' : item.rescuability >= 0.6 ? 'var(--accent-orange)' : 'var(--accent-red)'}">${item.rescuability.toFixed(3)}</td>
            `;
            
            // Eğer aktif satır buysa işaretle
            if (activeRow && activeRow.cells[0].innerText === item.variant) {
                tr.className = "active-row";
                activeRow = tr;
            }
            
            tbody.appendChild(tr);
        });
    }

    let activeRow = null;

    function selectVariant(item, trElement) {
        if (activeRow) activeRow.classList.remove("active-row");
        activeRow = trElement;
        activeRow.classList.add("active-row");

        document.getElementById("detailEmptyState").style.display = "none";
        document.getElementById("detailContent").style.display = "block";

        document.getElementById("detailVariantName").innerText = item.variant;
        
        const scoreCircle = document.getElementById("detailScoreCircle");
        scoreCircle.className = "score-circle " + getScoreClass(item.rescuability);
        
        document.getElementById("detailScoreVal").innerText = item.rescuability.toFixed(3);
        document.getElementById("detailWt").innerText = item.wt_aa;
        document.getElementById("detailMut").innerText = item.mut_aa;
        document.getElementById("detailGrantham").innerText = item.grantham.toFixed(1);
        
        const chargeText = `${getChargeVal(item.wt_aa, currentLang)} ➔ ${getChargeVal(item.mut_aa, currentLang)}`;
        document.getElementById("detailCharge").innerText = chargeText;
        
        document.getElementById("detailVolume").innerText = item.volume_delta.toFixed(1);
        
        // Unresolved loop kontrolü
        const isUnresolved = (item.rsa === 0.0 || item.rsa === 1.0) && item.isasa === 0.0 && item.displacement === 0.0;
        const unresolvedText = currentLang === 'tr' ? 'Düzensiz Döngü' : 'Disordered Loop';
        document.getElementById("detailDisp").innerText = isUnresolved ? unresolvedText : item.displacement.toFixed(3) + " Å";
        
        // Stratejiyi dile göre çevir
        const stratMap = currentLang === 'tr' ? STRATEGY_TR : STRATEGY_EN;
        document.getElementById("detailStrategy").innerText = stratMap[item.strategy] || item.strategy;
    }

    function filterData() {
        const searchVal = document.getElementById("searchInput").value.toLowerCase().trim();
        const mechVal = document.getElementById("mechFilter").value;
        
        let filtered = variantsData;
        
        if (searchVal) {
            filtered = filtered.filter(d => d.variant.toLowerCase().includes(searchVal));
        }
        
        if (mechVal !== "all") {
            filtered = filtered.filter(d => d.mechanism === mechVal);
        }
        
        displayTable(filtered);
    }

    // Tab değiştirme fonksiyonu
    function switchTab(tabId, btnElement) {
        const contents = document.getElementsByClassName("tab-content");
        for (let i = 0; i < contents.length; i++) {
            contents[i].classList.remove("active");
        }
        document.getElementById(tabId).classList.add("active");

        const buttons = document.getElementsByClassName("tab-btn");
        for (let i = 0; i < buttons.length; i++) {
            buttons[i].classList.remove("active");
        }
        btnElement.classList.add("active");
    }

    // Chart.js Kurulumu
    let distributionChart = null;

    function setupChart() {
        const ctx = document.getElementById('distributionChart').getContext('2d');
        
        const counts = {
            'dimerization': 0,
            'folding-core': 0,
            'cap-folding': 0,
            'activator-binding': 0,
            'catalysis': 0
        };
        
        variantsData.forEach(d => {
            if (counts[d.mechanism] !== undefined) counts[d.mechanism]++;
        });

        if (distributionChart) distributionChart.destroy();
        
        distributionChart = new Chart(ctx, {
            type: 'doughnut',
            data: {
                labels: Object.keys(counts).map(key => currentLang === 'tr' ? MECH_MAP_TR[key] : MECH_MAP_EN[key]),
                datasets: [{
                    data: Object.values(counts),
                    backgroundColor: ['#3b82f6', '#ef4444', '#f59e0b', '#10b981', '#dc2626'],
                    borderWidth: 1,
                    borderColor: 'rgba(255,255,255,0.06)'
                }]
            },
            options: {
                responsive: true,
                maintainAspectRatio: false,
                plugins: {
                    legend: {
                        position: 'right',
                        labels: {
                            color: '#94a3b8',
                            font: { size: 9, weight: '600' }
                        }
                    }
                }
            }
        });
    }

    // Sayfa yüklendiğinde
    window.onload = () => {
        try {
            // Başlangıç dilini ayarla
            applyTranslations();
        } catch (e) {
            console.error("Dil yukleme hatasi:", e);
        }
        
        try {
            if (typeof Chart !== 'undefined') {
                setupChart();
            } else {
                console.warn("Chart.js yuklenemedi. Grafik pasif.");
                document.getElementById("distributionChart").parentElement.innerHTML = 
                    "<p style='color: var(--text-muted); font-size: 0.9rem; text-align: center; padding-top: 2rem;'>Cevrimdisi mod: Grafik yuklenemedi.</p>";
            }
        } catch (e) {
            console.error("Grafik yukleme hatasi:", e);
        }
    };
</script>

</body>
</html>
"""
    
    # 4. Verileri .replace() kullanarak HTML şablonuna gömme
    html_content = html_content.replace("{json_data}", json_data)
    html_content = html_content.replace("{classification_report}", class_report_text)
    html_content = html_content.replace("{interactions_report}", bonds_html)
    html_content = html_content.replace("{project_report_tr}", report_tr_html)
    html_content = html_content.replace("{project_report_en}", report_en_html)
    
    out_path = os.path.join(RES, "dashboard.html")
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(html_content)
        
    print(f"[ok] Dashboard oluşturuldu, TR/EN çift tez entegre edildi -> {out_path}")

if __name__ == "__main__":
    main()
