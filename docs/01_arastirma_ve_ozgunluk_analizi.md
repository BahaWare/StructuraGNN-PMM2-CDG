# PMM2-CDG Projesi — Derin Araştırma ve Özgünlük Analizi

*Literatür taraması: PubMed, Consensus, Scholar Gateway (Wiley), web · 15 Temmuz 2026*

---

## 1. Hastalık ve moleküler temel

PMM2-CDG (fosfomannomutaz 2 eksikliği), en sık görülen konjenital glikozilasyon bozukluğudur. PMM2 enzimi mannoz-6-fosfatı mannoz-1-fosfata çevirir; bu, N-glikozilasyon için gereken GDP-mannozun öncülüdür. Enzim eksikliği çok-sistemli, ağır ve **tedavisi olmayan** bir hastalığa yol açar. Hastalığın en sık nedeni **kararsızlaştırıcı (destabilizing) missense mutasyonlar**dır — yani protein üretilir ama katlanamaz/çabuk yıkılır. Bu, "artık aktiviteyi kurtarma" (residual activity rescue) yaklaşımını mantıklı kılar.

PMM2 bir **homodimer**dir; her alt birim bir çekirdek (core) katalitik domain ve bir kapak (cap) domaininden oluşur. Aktivatörü glukoz-1,6-bifosfat (Glc-1,6-P₂), iki Mg²⁺ iyonu (biri katalitik, biri yapısal) ve dimer arayüzünü güçlendiren bir Cl⁻ iyonu vardır.

## 2. Farmakoşaperon (PC) yaklaşımı — neden mantıklı?

Kararsız mutant enzimi bağlanıp stabilize eden küçük moleküllere **farmakoşaperon** denir. Bunlar mutant proteinin katlanmasını/dimerleşmesini destekleyip artık aktiviteyi yükseltebilir. PMM2-CDG için en umut verici tedavi stratejilerinden biri olarak görülüyor.

## 3. Prior art — DÜRÜST DURUM (özgünlük için kritik)

Bu alan sanıldığından **olgun**. Projeyi tasarlarken bunları bilmek zorundayız, çünkü TÜBİTAK jürisi de aynı aramayı yapacak:

- **Briso-Montiano et al. 2021 (J Inherit Metab Dis)** — PMM2'nin 5 tam kristal yapısını (yabanıl tip + T237M, aktivatör bağlı/bağsız; PDB 7O1B/7O4G/7O0C/7O58/7O5Z) çözdü. Daha da önemlisi, **101 hasta varyantının 93'ünü 5 patojenik mekanizma sınıfına** ayırdı: (i) çekirdek domain katlanması, (ii) kapak domain katlanması, (iii) linker-2 esnekliği, (iv) dimerizasyon, (v) aktivatör bağlanması/kataliz. Çekirdek varyantlarının ~%80'ini, kapak varyantlarının ~%50'sini PC adayı olarak önerdi. → **"Varyantları mekanizmaya göre sınıflandırma" işi büyük ölçüde yapılmış.**
- **Yuste-Checa et al. 2017 (Human Mutation)** — 10.000 bileşiklik kütüphaneyi diferansiyel taramalı florimetri (DSF) ile taradı; PMM2'yi stabilize eden 8 bileşik, 4 potansiyel PC buldu.
- **Segovia-Falquina et al. 2022 (Human Mutation)** — ~20 klinik varyantı deneysel olarak karakterize eden bir "kurtarılabilirlik seçim platformu" kurdu; "compound VIII"in kararsız mutantların termal stabilitesini geri kazandırdığını gösterdi.
- **Yapı-temelli virtual screening çalışması (2020)** — D65Y, I132N/T, F183S mutasyonlarına karşı inhibitör/PC taraması yaptı (PredictSNP/iStable/Align-GVGD + docking).
- Ayrıca β-glukoz-1,6-bifosfat ve inhibe-etmeyen bir üre türevi PC olarak gösterilmiş.

**Sonuç:** Naif "varyant sınıflandır + docking yap" projesi bu literatürle çakışır ve özgünlük savunması zayıf kalır.

### 3.1. En güncel gelişmeler (2024-2025) — dürüst uyarı

- **Epalrestat (Faz III, açık-etikete geçiş — Mart 2024).** 38 çocuk hastalık; ara analiz sonrası bağımsız komite açık-etiket geçişi önerdi. Mekanizma: aldoz redüktaz inhibisyonu → glukoz-1,6-bifosfat (G16BP) artışı → PMM2 **dimer stabilizasyonu**. Yani "dimer stabilizasyonu" klinik olarak *doğrulanmış* bir tedavi mantığı — bu, bizim dimer-arayüzü odağımızı güçlü kılar (klinik gerçeklikle bağlı).
- **"PMM2'nin yüksek konformasyonel esnekliği" (bioRxiv 2025).** Farmakoşaperon tasarımı için esneklik/stabilite implikasyonları — yöntemimizde konformasyonel çeşitliliği (birden çok PDB durumu) hesaba katmamız gerektiğini gösterir.
- **"In silico PMM2 dimer arayüz stabilitesi ve PMM1 ile heterodimerizasyon" (Preprints/2025).** DİKKAT: birileri dimer arayüzünü *in silico* incelemeye başlamış. Bu, "sadece dimer arayüzü stabilitesi" açısını kısmen doldurur. **Farkımız:** biz izole bir arayüz analizi değil; (a) tüm varyant spektrumunu 5 mekanizmaya ayıran, (b) uzman ground-truth'a karşı doğrulanan, (c) mekanizma-sınıfına-özel farmakoşaperon eşleştiren bir *bütünleşik rescuability haritası* kuruyoruz. Bu ön-baskı çıktığı için dimer-arayüzünü tek özgünlük dayanağı yapmıyoruz; asıl wedge **doğrulanmış, sınıf-ayrıştırmalı bütünleşik harita**.

## 4. Bizim özgünlük boşluğumuz (savunulabilir wedge)

Prior art'ın **yapmadığı** ve bir lise öğrencisinin hesaplamalı olarak yapabileceği üç şey:

1. **Tekrarlanabilir, otomatik bir hesaplama pipeline'ının uzman sınıflandırmasını yeniden üretebilmesi.** Briso-Montiano'nun sınıflandırması uzman görsel/yapısal inceleme ile yapıldı — açık, kodla tekrarlanabilir, ölçeklenebilir bir yöntem değil. Biz yapısal öznitelikler (burial/RSA, aktivatör/Mg/dimer-arayüz mesafeleri, ikincil yapı) + ΔΔG'den **otomatik bir sınıflandırıcı** kurup, onu **93-varyant uzman ground-truth'una karşı doğrularız**. Elimizde doğrulama zemini olması projeyi *falsifiye edilebilir* ve titiz yapar — yarışma için altın değerinde.
2. **Güncel ClinVar'a genişletme.** 2021'den bu yana ClinVar'a yeni PMM2 varyantları eklendi. Doğrulanmış pipeline'ı bu **yeni, henüz sınıflandırılmamış** varyantlara uygulayıp mekanizma + kurtarılabilirlik tahmini üretmek gerçek yeni bilgidir.
3. **Dimer arayüzü odaklı farmakoşaperon taraması.** Önceki PC'lerin çoğu aktivatör cebini / G16BP taklitlerini hedefledi. **Dimerizasyon-kusurlu** varyantlar için dimer arayüzü / allosterik cepleri hedefleyen stabilizatörler büyük ölçüde keşfedilmemiş — burası açık.

**Nihai proje sorusu:** *"Hangi mutasyon sınıfı hangi stabilizasyon stratejisinden yararlanır ve hangileri kurtarılamaz?"* — basit "en düşük docking skoru hangisi?" sorusundan bilimsel olarak açıkça ayrışır.

## 5. Yöntem literatürü (kullanacağımız araçlar)

- **Yapısal öznitelik:** Biopython, freesasa (RSA), DSSP (ikincil yapı).
- **ΔΔG (kararlılık değişimi):** FoldX (altın standart, akademik ücretsiz) veya ThermoMPNN/ESM (GPU-dostu, hızlı) veya DDGun3D (açık kaynak).
- **Docking:** AutoDock Vina + Meeko; repurposing kütüphaneleri (DrugBank onaylılar, ZINC-FDA).
- **Doğrulama:** Briso-Montiano 93-varyant sınıflandırması (karışıklık matrisi, doğruluk, F1), ve bilinen PC'ler (compound VIII, G16BP) pozitif kontrol olarak.
- **İstatistik:** sınıf-öznitelik ayrımı için ROC/AUC, permütasyon testi.

## 6. Riskler ve azaltma

- **Ağır hesap (MD, docking):** bu ortamda değil, Colab/yerel GPU'da koşulur; pipeline kodu hazır.
- **Ground-truth transkripsiyonu:** Briso-Montiano ek tablosundaki 93-varyant sınıfı elle/yarı-otomatik veri setine işlenmeli (kritik ilk veri işi).
- **Özgünlük çakışması:** dimer-arayüzü ve güncel-varyant genişletmesi öne çıkarılarak yönetilir.

---

## Kaynaklar

- Briso-Montiano Á. et al. (2021/2022). *Insight on molecular pathogenesis and pharmacochaperoning potential in phosphomannomutase 2 deficiency, provided by novel human phosphomannomutase 2 structures.* J Inherit Metab Dis. https://consensus.app/papers/details/85a97cdee0ec5152b91b013f1920d442/
- Segovia-Falquina C. et al. (2022). *A functional platform for the selection of pathogenic variants of PMM2 amenable to rescue via the use of pharmacological chaperones.* Human Mutation. https://consensus.app/papers/details/8917e84005a05b98bff7be2efb0ff271/
- Yuste-Checa P. et al. (2017). *Pharmacological Chaperoning: A Potential Treatment for PMM2-CDG.* Human Mutation. https://consensus.app/papers/details/1bc453bd79db56988a9aed90b52ab59b/
- Ray A., Dey S., Sur D. (2026). *Blueprint for Drug Repurposing Success.* Drug Development Research. https://onlinelibrary.wiley.com/ai/10.1002/ddr.70270
- PDB yapıları: [7O1B](https://www.rcsb.org/structure/7O1B), [7O5Z](https://www.rcsb.org/structure/7O5Z)
- β-Glc-1,6-P₂ farmakoşaperon: https://www.mdpi.com/1422-0067/20/17/4164

*Consensus not: Create or connect a free Consensus account to return more than 3 results per search in Claude Code — https://consensus.app/sign-up/?utm_source=claude_code&auth=claude_code*
