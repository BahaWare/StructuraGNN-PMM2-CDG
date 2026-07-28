#!/usr/bin/env python3
"""
PMM2-CDG Rescuability Projesi
Adım 05: Grafik Sinir Ağı (GCN) ile Mekanizma Sınıflandırması.

Bu betik:
  1. PDB 7O1B yapısından alfa karbon (C-alpha) koordinatlarını çıkarır.
  2. 8 Å eşik değeri kullanarak bir Protein Kontak Grafı (Adjacency Matrix) oluşturur.
  3. Varyantların yapısal özellikleri ve kararlılık (ΔΔG) verilerini düğüm (node) öznitelikleri yapar.
  4. PyTorch ile özel bir Graf Konvolüsyon Katmanı (GCN) tanımlar.
  5. Düğüm düzeyinde (node-level) sınıflandırma yaparak varyantların patojenik mekanizmasını tahmin eder.
  6. Uzman sınıflandırmasına karşı doğrulama raporu ve kararsızlık matrisi üretir.
"""
import os
import random
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.optim as optim
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import classification_report, confusion_matrix

# Tohum sabitleme (tekrarlanabilirlik için)
torch.manual_seed(42)
np.random.seed(42)
random.seed(42)

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")
MODELS = os.path.join(BASE, "models")
STRUCT = os.path.join(BASE, "structures")
os.makedirs(RES, exist_ok=True)
os.makedirs(MODELS, exist_ok=True)

PDB_PATH = os.path.join(STRUCT, "7O1B.pdb")
CLASSES = ["folding-core", "cap-folding", "dimerization", "activator-binding", "catalysis"]
CLASS_MAP = {c: i for i, c in enumerate(CLASSES)}

# --- Custom Graph Convolutional Network Layer in Pure PyTorch ---
class GCNLayer(nn.Module):
    def __init__(self, in_features, out_features):
        super(GCNLayer, self).__init__()
        self.linear = nn.Linear(in_features, out_features)

    def forward(self, x, adj):
        # adj: normalized adjacency matrix (N, N)
        # x: node features (N, in_features)
        support = torch.matmul(adj, x)
        output = self.linear(support)
        return output

class ProteinGCN(nn.Module):
    def __init__(self, in_features, hidden_dim, num_classes, mutation_delta_dim=3):
        """GCN mimarisi.
        
        in_features: Graf dugum ozellikleri (WT-sadece yapisal ozellikler: RSA, mesafeler, konservasyon vb.)
        mutation_delta_dim: Varyant-spesifik mutasyon delta ozellikleri (Grantham, charge, volume).
            Bu ozellikler dugum matrisinde DEGIL, classifier katmaninda ayri gonderilir.
            Boylece ayni pozisyonda birden fazla varyant (orn. p.D65Y ve p.D65G) birbirinin
            ozelliklerini ezmez - her varyant kendi mutasyon deltasini tasir.
        """
        super(ProteinGCN, self).__init__()
        self.gcn1 = GCNLayer(in_features, hidden_dim)
        self.gcn2 = GCNLayer(hidden_dim, hidden_dim)
        # Siniflandirici: GCN temsili + varyant-spesifik mutasyon deltalari
        self.fc = nn.Linear(hidden_dim + mutation_delta_dim, num_classes)
        self.dropout = nn.Dropout(0.2)

    def forward(self, x, adj, target_node_indices, mutation_deltas):
        """mutation_deltas: (batch_size, mutation_delta_dim) - her varyant icin ayri."""
        # x: (N, in_features) - WT yapisal ozellikler
        # adj: (N, N)
        h = self.gcn1(x, adj)
        h = torch.relu(h)
        h = self.dropout(h)

        h = self.gcn2(h, adj)
        h = torch.relu(h)

        # Sadece hedef rezidulerin GCN temsillerini sec
        node_representations = h[target_node_indices]  # (batch_size, hidden_dim)

        # Varyant-spesifik mutasyon deltalarini birlestir (overwrite sorunu olmaz)
        combined = torch.cat([node_representations, mutation_deltas], dim=1)  # (batch_size, hidden_dim + delta_dim)

        out = self.fc(combined)
        return out

# --- Graph Construction Helper ---
def build_protein_graph(pdb_path, chain_id="A", threshold=8.0):
    """PDB dosyasından C-alpha atomları arası uzaklığa göre grafik komşuluk matrisi (adj) oluşturur."""
    from Bio.PDB import PDBParser
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("PMM2", pdb_path)
    model = structure[0]
    chain = model[chain_id]
    
    residues = [r for r in chain if r.id[0] == " "]
    coords = []
    positions = []
    
    for r in residues:
        if "CA" in r:
            coords.append(r["CA"].get_coord())
            positions.append(r.id[1]) # Rezidü numarası
            
    coords = np.array(coords)
    num_nodes = len(coords)
    
    # Mesafe matrisi
    dists = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=-1)
    
    # Komşuluk matrisi (A)
    adj = (dists <= threshold).astype(float)
    
    # Kendine bağlantı ekleme (Self-loops): A_tilde = A + I
    adj_tilde = adj + np.eye(num_nodes)
    
    # Derece matrisi normalizasyonu: D^-1/2 * A_tilde * D^-1/2
    degrees = np.sum(adj_tilde, axis=1)
    deg_inv_sqrt = 1.0 / np.sqrt(degrees)
    deg_inv_sqrt[np.isinf(deg_inv_sqrt)] = 0.0
    D_inv_sqrt = np.diag(deg_inv_sqrt)
    
    adj_norm = D_inv_sqrt @ adj_tilde @ D_inv_sqrt
    
    return adj_norm, positions

def prepare_data():
    feat_path = os.path.join(DATA, "pmm2_variants_with_features.csv")
    gt_path = os.path.join(DATA, "ground_truth_template.csv")

    if not os.path.exists(feat_path) or not os.path.exists(gt_path):
        raise SystemExit("[hata] Gerekli veri dosyalari eksik. Onceki adimlari calistirin.")

    df = pd.read_csv(feat_path)
    gt = pd.read_csv(gt_path)

    # Sadece ground truth etiketli olanları al
    gt = gt[gt["mechanism_expert"].astype(str).str.strip().str.len() > 0]
    df = df.merge(gt[["variant", "mechanism_expert"]], on="variant", how="inner")

    ddg_path = os.path.join(DATA, "pmm2_ddg.csv")
    if os.path.exists(ddg_path):
        dd = pd.read_csv(ddg_path)
        col = [c for c in dd.columns if c.startswith("ddg")]
        if col:
            df = df.merge(dd[["variant", col[0]]].rename(columns={col[0]: "ddg"}), on="variant", how="left")

    if "ddg" not in df:
        df["ddg"] = 0.0

    # Boş değerleri doldur
    df = df.fillna(0.0)

    return df

def main():
    print("[..] Protein grafi yapilandiriliyor (PDB 7O1B)")
    adj_norm, residue_positions = build_protein_graph(PDB_PATH, chain_id="A", threshold=8.0)
    num_nodes = len(residue_positions)
    print(f"[ok] Graf olusturuldu: {num_nodes} dugum (rezidu)")

    df = prepare_data()
    print(f"[ok] {len(df)} etiketli varyant verisi yuklendi.")

    # Pozisyonları graf düğüm indeksleriyle eşleştir
    pos_to_node_idx = {pos: idx for idx, pos in enumerate(residue_positions)}

    # WT-sadece dugum ozellikleri: yapisal + konservasyon (7 ozellik).
    # Mutasyon deltalari (Grantham, charge, volume) dugumde SAKLANMAZ;
    # her varyant icin ayri tensor olarak tutulur -> overwrite sorunu olmaz.
    WT_FEATURE_COLS = ["rsa", "dist_activator", "dist_mg", "dist_dimer_interface",
                       "conservation", "isasa", "displacement"]
    WT_DIM = len(WT_FEATURE_COLS)
    MUTATION_DELTA_COLS = ["grantham", "charge_delta", "volume_delta"]
    MUTATION_DIM = len(MUTATION_DELTA_COLS)

    node_features = np.zeros((num_nodes, WT_DIM))

    # Rezidü özellik veri setini yükle (WT yapisal ozellikler)
    res_feat_path = os.path.join(DATA, "pmm2_residue_features.csv")
    if os.path.exists(res_feat_path):
        res_df = pd.read_csv(res_feat_path).fillna(0.0)
        col_map = {"rsa": 0, "dist_activator": 1, "dist_mg": 2, "dist_dimer_interface": 3,
                   "conservation": 4, "isasa": 5, "displacement": 6}
        for _, r in res_df.iterrows():
            pos = int(r["position"])
            if pos in pos_to_node_idx:
                n_idx = pos_to_node_idx[pos]
                for col, f_idx in col_map.items():
                    node_features[n_idx, f_idx] = r.get(col, 0.0)
    
    # PyTorch Tensörlerine Dönüştür
    X = torch.FloatTensor(node_features)   # (N, WT_DIM) - paylasilan WT yapisal ozellikler
    A = torch.FloatTensor(adj_norm)
    
    # Varyant hedef indeksleri, etiketleri ve mutasyon deltalari (her varyant icin ayri)
    target_node_indices = []
    mutation_delta_list = []  # (grantham, charge_delta, volume_delta) - her varyant icin
    labels = []
    
    for _, r in df.iterrows():
        pos = int(r["position"])
        if pos in pos_to_node_idx:
            target_node_indices.append(pos_to_node_idx[pos])
            labels.append(CLASS_MAP[r["mechanism_expert"]])
            # Mutasyon deltalari: her varyanta ozel, dugumde saklanmaz
            mutation_delta_list.append([
                float(r.get("grantham", 0.0)),
                float(r.get("charge_delta", 0.0)),
                float(r.get("volume_delta", 0.0)),
            ])
            
    target_node_indices = torch.LongTensor(target_node_indices)
    mutation_deltas_all = torch.FloatTensor(mutation_delta_list)  # (n_variants, 3)
    labels = torch.LongTensor(labels)
    
    # 5-Fold Çapraz Doğrulama
    k = 3
    skf = StratifiedKFold(n_splits=k, shuffle=True, random_state=42)

    all_preds = np.zeros(len(df))
    losses = []

    print(f"\n[..] Graf Sinir Agi (GCN) {k}-Fold Capraz Dogrulama basliyor...")
    class_counts = {CLASSES[i]: int((labels == i).sum()) for i in range(len(CLASSES))}
    sparse = ", ".join(f"{name}={count}" for name, count in class_counts.items() if count < k)
    print(f"     NOT: Fold sayisindan az ornekli siniflar ({sparse}) icin F1 guvenilir degildir.")
    print(f"     Bu veri buyuklugu kisitlamasidir; transductive degerlendirme yapilmaktadir.")

    for fold, (train_idx, val_idx) in enumerate(skf.split(df, labels)):
        model = ProteinGCN(in_features=WT_DIM, hidden_dim=32, num_classes=5, mutation_delta_dim=MUTATION_DIM)
        optimizer = optim.Adam(model.parameters(), lr=0.01, weight_decay=5e-4)
        criterion = nn.CrossEntropyLoss()

        train_targets = target_node_indices[train_idx]
        train_deltas = mutation_deltas_all[train_idx]
        train_labels = labels[train_idx]
        val_targets = target_node_indices[val_idx]
        val_deltas = mutation_deltas_all[val_idx]
        val_labels = labels[val_idx]

        # Eğitim
        model.train()
        fold_losses = []
        for epoch in range(250):
            optimizer.zero_grad()
            out = model(X, A, train_targets, train_deltas)
            loss = criterion(out, train_labels)
            loss.backward()
            optimizer.step()
            fold_losses.append(loss.item())

        losses.append(fold_losses)

        # Değerlendirme
        model.eval()
        with torch.no_grad():
            val_out = model(X, A, val_targets, val_deltas)
            preds = torch.argmax(val_out, dim=1).numpy()
            all_preds[val_idx] = preds

        print(f"Fold {fold+1} tamamlandi.")
        
    # Rapor ve Karışıklık Matrisi
    report = classification_report(labels.numpy(), all_preds, target_names=CLASSES, zero_division=0)
    cm = confusion_matrix(labels.numpy(), all_preds)
    
    report_file = os.path.join(RES, "gnn_classification_report.txt")
    with open(report_file, "w") as f:
        f.write(f"Graf Sinir Agi (GCN) Modeli Raporu\n")
        f.write(f"Toplam Varyant Sayisi: {len(df)}\n\n")
        f.write(report)
        
    print("\n=== GRAF SINIR AGI (GCN) TAHMIN RAPORU ===")
    print(report)
    
    # Eğitim Kayıp Eğrisi (Training Loss Curve)
    fig, ax = plt.subplots(figsize=(6, 4))
    for i, fold_l in enumerate(losses):
        ax.plot(fold_l, label=f"Fold {i+1}")
    ax.set_xlabel("Epoch")
    ax.set_ylabel("Kayıp (Loss)")
    ax.set_title("GCN Eğitim Kayıp Eğrileri")
    ax.legend()
    plt.tight_layout()
    fig.savefig(os.path.join(RES, "gnn_training_loss.png"), dpi=150)
    
    # Karışıklık Matrisi Çizimi
    fig2, ax2 = plt.subplots(figsize=(6, 5))
    im = ax2.imshow(cm, cmap="Purples")
    ax2.set_xticks(range(5)); ax2.set_xticklabels(CLASSES, rotation=45, ha="right", fontsize=8)
    ax2.set_yticks(range(5)); ax2.set_yticklabels(CLASSES, fontsize=8)
    for i in range(5):
        for j in range(5):
            ax2.text(j, i, cm[i, j], ha="center", va="center",
                     color="white" if cm[i, j] > cm.max()/2 else "black")
    ax2.set_xlabel("Tahmin"); ax2.set_ylabel("Uzman (ground-truth)")
    ax2.set_title("GCN Karışıklık Matrisi (Cross-Validation)")
    plt.colorbar(im); plt.tight_layout()
    fig2.savefig(os.path.join(RES, "gnn_confusion_matrix.png"), dpi=150)
    
    # Tüm modeli tüm veriyle eğit ve kaydet
    final_model = ProteinGCN(in_features=WT_DIM, hidden_dim=32, num_classes=5, mutation_delta_dim=MUTATION_DIM)
    optimizer = optim.Adam(final_model.parameters(), lr=0.01, weight_decay=5e-4)
    criterion = nn.CrossEntropyLoss()

    final_model.train()
    for epoch in range(300):
        optimizer.zero_grad()
        out = final_model(X, A, target_node_indices, mutation_deltas_all)
        loss = criterion(out, labels)
        loss.backward()
        optimizer.step()

    # Predict for all variants in data/pmm2_variants_with_features.csv using final model
    final_model.eval()
    feat_path = os.path.join(DATA, "pmm2_variants_with_features.csv")
    all_df = pd.read_csv(feat_path).fillna(0.0)
    all_targets = []
    all_mutation_deltas = []
    valid_indices = []

    for idx, r in all_df.iterrows():
        pos = int(r["position"])
        if pos in pos_to_node_idx:
            all_targets.append(pos_to_node_idx[pos])
            all_mutation_deltas.append([
                float(r.get("grantham", 0.0)),
                float(r.get("charge_delta", 0.0)),
                float(r.get("volume_delta", 0.0)),
            ])
            valid_indices.append(idx)

    if all_targets:
        with torch.no_grad():
            all_targets_t = torch.LongTensor(all_targets)
            all_deltas_t = torch.FloatTensor(all_mutation_deltas)
            outputs = final_model(X, A, all_targets_t, all_deltas_t)
            predictions = torch.argmax(outputs, dim=1).numpy()

            for v_idx, pred_class_idx in zip(valid_indices, predictions):
                all_df.at[v_idx, "mechanism_predicted"] = CLASSES[pred_class_idx]

    all_df.to_csv(feat_path, index=False)
    print("[ok] GCN tahminleri varyant+ozellik tablosuna (mechanism_predicted) yazildi.")

    torch.save(final_model.state_dict(), os.path.join(MODELS, "gnn_mechanism_classifier.pt"))
    print("\n[ok] GCN Modeli kaydedildi -> models/gnn_mechanism_classifier.pt")
    print("[ok] Grafik çıktıları kaydedildi: results/gnn_training_loss.png, results/gnn_confusion_matrix.png")

if __name__ == "__main__":
    main()
