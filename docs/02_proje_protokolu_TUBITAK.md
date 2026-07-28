# TÜBİTAK 2204-A Proje Protokolü

**Ana alan:** Biyoloji · **Tematik alan:** Genetik ve Biyoteknoloji
*(Alternatif tematik bağ: Sağlıklı Yaşam / Biyomedikal Cihaz Teknolojileri — jüri yönlendirmesine göre)*

---

## Proje Başlığı (öneri)

**"PMM2-CDG'de Patojenik Missense Varyantlarının Mekanizma-Temelli Kurtarılabilirlik (Rescuability) Haritası: Uzman Sınıflandırmasına Karşı Doğrulanmış, Tekrarlanabilir Bir Hesaplamalı Yaklaşım ve Dimer-Arayüzü Odaklı Farmakoşaperon Adaylarının Belirlenmesi"**

Kısa başlık: *"PMM2-CDG için bilgisayarlı kurtarılabilirlik haritası."*

## 1. Özet

En sık konjenital glikozilasyon bozukluğu olan PMM2-CDG'nin tedavisi yoktur. Hastalığa yol açan mutasyonların çoğu enzimi kararsızlaştırır; bu da mutant enzimi stabilize eden küçük moleküllerle (farmakoşaperon) "artık aktivite kurtarma" yaklaşımını mümkün kılar. Ancak hangi mutasyonun hangi mekanizmayla bozulduğu ve dolayısıyla hangi stabilizasyon stratejisine yanıt vereceği hastadan hastaya değişir. Bu proje, PMM2 varyantlarını yapısal özniteliklerden **otomatik ve tekrarlanabilir biçimde** mekanizma sınıflarına ayıran bir hesaplama hattı kurar, bunu literatürdeki uzman sınıflandırmasına karşı doğrular, güncel varyantlara genişletir ve özellikle az çalışılmış dimer-arayüzü hedefli farmakoşaperon adaylarını tarar. Çıktı, klinik olarak yorumlanabilir bir "varyant → mekanizma → strateji → aday molekül" haritasıdır.

## 2. Amaç ve Hipotezler

**Amaç:** PMM2-CDG missense varyantları için mekanizma-temelli, doğrulanmış bir kurtarılabilirlik haritası üretmek.

- **H1:** Yapısal öznitelikler (gömükluk/RSA, aktivatör/Mg/dimer-arayüz mesafeleri, ikincil yapı, ΔΔG) tek başına, uzmanların elle yaptığı 5-sınıflı mekanizma ayrımını yüksek doğrulukla (hedef: doğruluk ≥ %75, sınıf-bazlı F1 raporlanır) yeniden üretebilir.
- **H2:** ΔΔG > 0 (kararsızlaştırıcı) olan varyantlar farmakoşaperona daha uygun olup, bu grup uzmanların "PC adayı" listesiyle anlamlı örtüşür.
- **H3:** Dimerizasyon-kusurlu varyantlar için dimer-arayüzü hedefli sanal tarama, aktivatör-cebi taramasına kıyasla bu alt grup için daha yüksek skorlu adaylar verir.

## 3. Özgün Değer

Alan olgun (varyant sınıflandırması ve deneysel PC taramaları yayınlanmış — bkz. `01_arastirma_ve_ozgunluk_analizi.md`). Bu projenin özgünlüğü üç noktada: (1) uzman sınıflandırmasını **kodla tekrarlanabilir** biçimde yeniden üretip **ground-truth'a karşı doğrulama**, (2) **güncel/yeni ClinVar varyantlarına genişletme**, (3) **dimer-arayüzü** odaklı, az çalışılmış farmakoşaperon niş. Proje "en düşük docking skoru" değil, "hangi mekanizma sınıfı hangi stratejiden yararlanır" sorusunu sorar.

## 4. Yöntem

**4.1. Veri toplama.** ClinVar'dan PMM2 (gen) patojenik/olası-patojenik missense varyantları + literatürden karakterize varyantlar (`data/pmm2_variants_curated.csv`). Ground-truth: Briso-Montiano 2021'in 93-varyant mekanizma sınıflandırması.

**4.2. Yapısal öznitelik çıkarımı** (`02_structural_features.py`). PDB 7O1B üzerinde her rezidü için RSA (freesasa), ikincil yapı (DSSP), aktivatör/Mg/dimer-arayüz mesafeleri (Biopython).

**4.3. ΔΔG kararlılık analizi** (`03_ddg_stability.py`). FoldX (altın standart) veya ThermoMPNN/DDGun; her varyant için kararlılık değişimi.

**4.4. Sınıflandırma ve doğrulama.** Öznitelik + ΔΔG → kural-temelli ve makine-öğrenmesi sınıflandırıcı; uzman ground-truth'a karşı karışıklık matrisi, doğruluk, F1, ROC-AUC. Pozitif kontrol: bilinen PC'ler.

**4.5. Dimer-arayüzü docking taraması** (`04_docking_prep.py`). AutoDock Vina; DrugBank-onaylı + ZINC-FDA kütüphaneleri; arayüz ve allosterik ceplere karşı; sınıfa özel aday sıralaması.

**4.6. Çıktı: rescuability haritası.** Her varyant için mekanizma sınıfı + kurtarılabilirlik skoru + önerilen strateji + en iyi aday molekül(ler).

## 5. Materyal ve Yöntem — Araçlar

Python (Biopython, freesasa, scikit-learn, pandas, matplotlib), DSSP, FoldX/ThermoMPNN, AutoDock Vina, PyMOL (görselleştirme). Tümü ücretsiz/açık veya akademik ücretsiz. Donanım: standart bilgisayar + gerektiğinde Google Colab (ücretsiz GPU).

## 6. İş-Zaman Planı (aylar var — rahat tempo)

| Aşama | İş | Süre |
|---|---|---|
| 1 | Veri seti + ground-truth transkripsiyonu (ClinVar + Briso-Montiano tablosu) | 2-3 hafta |
| 2 | Yapısal öznitelik hattı + doğrulama | 3-4 hafta |
| 3 | ΔΔG hesapları + sınıflandırıcı + istatistik | 3-4 hafta |
| 4 | Dimer-arayüzü docking taraması | 4-5 hafta |
| 5 | Rescuability haritası + görselleştirme | 2-3 hafta |
| 6 | Rapor + poster + sunum | 2-3 hafta |

## 7. Beklenen Çıktılar

Doğrulanmış bir sınıflandırma hattı; güncel varyantlar için mekanizma+kurtarılabilirlik tahminleri; dimer-arayüzü farmakoşaperon aday listesi; klinik olarak yorumlanabilir rescuability haritası; tekrar-üretilebilir açık kod.

## 8. Etik ve Güvenlik

Yalnızca halka açık veri tabanları ve hesaplamalı yöntemler kullanılır; insan/hayvan deneyi yoktur. Bulgular tedavi önerisi değil, deneysel doğrulama için hipotez üretir (bu, raporda açıkça belirtilir).

## 9. Sınırlılıklar

Hesaplamalı tahminler deneysel doğrulama gerektirir; ΔΔG ve docking yöntemlerinin hata payı vardır (bu yüzden birden çok yöntem + pozitif kontrol kullanılır). Tek bir yabanıl-tip yapı kullanılır; büyük konformasyon değişiklikleri sınırlı temsil edilir.

---

*Bu protokol, projeye başlarken kesinleşen çerçeveyi yansıtır. Detaylı literatür ve özgünlük gerekçesi için `01_arastirma_ve_ozgunluk_analizi.md` dosyasına bakınız.*
