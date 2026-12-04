# 01 — Haşhaşta (*Papaver somniferum*) Promotör Metilasyonu Değişen Gen Ailelerinin Fizikokimyasal Karakterizasyonu

## Amaç

Aksoylu & Türktaş (*PLOS ONE*, 2025) çalışmasının Ek Dosya S5 (*S5 File*) verisinde gövde dokusunda promotör DNA metilasyonu değişen genler arasından öne çıkan 5 gen ailesinin (**ABC**, **P450**, **F-box**, **PPR**, **WRKY**) protein dizileri NCBI E-utilities API aracılığıyla otomatik olarak çekilmiş ve fizikokimyasal özellikleri istatistiksel olarak karşılaştırılmıştır.

> **Biyolojik Not:** DNA metilasyonu proteinin amino asit dizisini veya yapısını değiştirmez; bu analizde diferansiyel metilasyonla ilişkilendirilen gen setinin protein düzeyindeki karakteristiği tanımlanmaktadır.

## İş Akışı

| Adım | Betik | Yöntem | Özet Sonuç |
|---|---|---|---|
| 1. Veri ayıklama | `adim1_veri.py` | S5 Excel'inin 3 sayfası (`O96S_O1S`, `O96S_ONPS`, `ONPS_O1S`) uzun formata çevrildi; `(LOC…)` regex ile ayıklandı ve 5 aileye filtrelendi. | 87 satır, **64 benzersiz gen** (F-box: 30, PPR: 20, P450: 7, ABC: 4, WRKY: 3) |
| 2. NCBI RefSeq çekme | `adim2_ncbi.py` | `Bio.Entrez` (`elink` `gene_protein_refseq` + `efetch` FASTA), 0,4 sn bekleme, yerel FASTA önbellekleme. | **64/64** gen için protein dizisi çekildi; her gen için en uzun izoform (eşitlikte en küçük `XP_` ID) seçildi. |
| 3. Fizikokimyasal hesaplama | `adim3_ozellik.py` | Biopython `ProtParam` (MW, pI, GRAVY, Instability index, Aromaticity) + Ikai (1980) formülü ile Aliphatic index. | Expasy ProtParam web aracıyla 3 örnek proteinde birebir doğrulandı. |
| 4. İstatistik & Excel | `adim4_excel.py` | Benzersiz genler (`n = 64`) üzerinden tanımlayıcı özet; yeterli örneklem boyutuna sahip 3 aile (F-box, PPR, P450) arasında Kruskal-Wallis + Benjamini-Hochberg (BH-FDR) + bağ düzeltmeli Dunn post-hoc testi. | [hashas_gen_aileleri_protparam.xlsx](cikti/hashas_gen_aileleri_protparam.xlsx) |
| 5. Görselleştirme & Rapor | `adim5_grafik.py`, `ozet_word.py` | Bireysel veri noktaları eklenmiş 4 panelli kutu grafikleri ve tek sayfalık özet belgesi. | [kutu_grafikleri.png](cikti/kutu_grafikleri.png) · [sunum_ozeti.pdf](cikti/sunum_ozeti.pdf) |

## Temel Bulgular

### Aile Düzeyinde Özet (Benzersiz Genler, Ortalama ± SS)

| Aile | n | Uzunluk (aa) | MW (kDa) | pI | GRAVY | Instability Index | Aromaticity | Aliphatic Index | Instability > 40 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **ABC** | 4 | 647.0 ± 418.8 | 71.4 ± 45.2 | 8.32 ± 0.27 | +0.093 ± 0.135 | 37.5 ± 4.2 | 0.101 ± 0.017 | 99.2 ± 3.3 | 1/4 |
| **ABC (ABCE hariç)** | 3 | 764.3 ± 424.9 | 84.0 ± 45.9 | 8.38 ± 0.28 | +0.159 ± 0.035 | 37.5 ± 5.1 | 0.097 ± 0.017 | 100.8 ± 0.9 | 1/3 |
| **P450** | 7 | 417.6 ± 134.7 | 47.6 ± 15.3 | 6.66 ± 1.15 | −0.217 ± 0.090 | 39.7 ± 5.5 | 0.096 ± 0.012 | 90.2 ± 6.9 | 3/7 |
| **F-box** | 30 | 369.3 ± 119.4 | 42.3 ± 13.7 | 6.75 ± 1.54 | −0.193 ± 0.154 | 44.2 ± 6.8 | 0.116 ± 0.020 | 87.9 ± 7.8 | 21/30 |
| **PPR** | 20 | 682.9 ± 214.3 | 76.7 ± 24.1 | 6.73 ± 1.21 | −0.106 ± 0.135 | 34.2 ± 4.7 | 0.085 ± 0.011 | 91.4 ± 6.4 | 1/20 |
| **WRKY** | 3 | 310.0 ± 13.9 | 34.7 ± 1.5 | 6.97 ± 1.83 | −0.678 ± 0.034 | 52.7 ± 2.7 | 0.088 ± 0.007 | 55.0 ± 3.5 | 3/3 |

### Öne Çıkan Yorumlar ve İstatistik (F-box, PPR, P450)

- **Hidrofobiklik (GRAVY):** Pozitif ortalama GRAVY gösteren tek aile zar taşıyıcısı **ABC**'dir (+0,093; transmembran bölgesi olmayan çözünür ABCE alt ailesi hariç +0,159). ER zarına tek N-terminal heliksle tutunan **P450**'lerde ortalama GRAVY negatif (−0,217) çıkmış, bu da GRAVY'nin tek başına tüm zar proteinlerini ayıramadığını göstermiştir.
- **Kararlılık (Instability index):** Kruskal-Wallis testi anlamlıdır ($H = 24.97$, $\text{FDR} = 1.4 \times 10^{-5}$). Dunn post-hoc testine göre **F-box** (44,2; 21/30 kararsız), **PPR**'den (34,2; 1/20 kararsız) anlamlı düzeyde daha kararsızdır ($\text{FDR} = 1.7 \times 10^{-6}$).
- **Uzunluk & MW:** **PPR** proteinleri (~683 aa), tekrarlayan pentatrikopeptit motifleriyle uyumlu biçimde hem F-box'tan ($\text{FDR} = 4.3 \times 10^{-6}$) hem P450'den ($\text{FDR} = 0.027$) anlamlı düzeyde uzundur.
- **Aromatiklik:** F-box (0,116), PPR'den (0,085) anlamlı düzeyde yüksektir ($\text{FDR} = 2.2 \times 10^{-6}$). **pI** açısından gruplar arasında fark bulunmamıştır ($p = 0.98$).
- **WRKY (tanımlayıcı):** En hidrofilik (−0,678), alifatik indeksi en düşük (55,0) ve tamamı kararsız sınıfta (3/3) yer alan aile olup çekirdek transkripsiyon faktörlerinin tipik profilini yansıtmaktadır.

![Gen ailelerinin fizikokimyasal özellikleri kutu grafikleri](cikti/kutu_grafikleri.png)

## Sınırlılıklar

1. **Küçük gruplar:** ABC (`n = 4`) ve WRKY (`n = 3`) için hipotez testi yapılmamış, yalnızca tanımlayıcı özet verilmiştir.
2. **LOC etiketi olmayan kayıtlar:** S5 dosyasında `(LOC…)` etiketi bulunmayan 12 benzersiz tanım (9'u PPR) kesin NCBI Gene ID eşleştirmesi yapılamadığı için analiz dışı bırakılmış ve izlenebilirlik adına [`cikti/adim1_locsuz.csv`](cikti/adim1_locsuz.csv) dosyasına kaydedilmiştir.
3. **Konum & kararlılık varsayımları:** Hücresel konum bilgisi literatür referanslıdır (hesaplanmamıştır); Instability index *in vitro* kararlılık tahminidir.
4. **Özel kayıtlar:** `LOC113346947` (P450, 192 aa) kısmi dizi olabilir; `LOC113349912` aynı karşılaştırmada hem hipo- hem hipermetile listesinde geçmektedir.

## Yeniden Çalıştırma

1. Kök dizindeki bağımlılıkları kurun: `pip install -r ../requirements.txt`
2. Aksoylu & Türktaş (2025) makalesinin Ek Dosya S5 (`journal.pone.0329855.s012.xlsx`) dosyasını `01-poppy-protparam/data/` klasörüne koyun.
3. `01-poppy-protparam/` klasörü içinden betikleri sırayla çalıştırın:

```bash
export NCBI_EMAIL="ornek@mail.com"
python adim1_veri.py
python adim2_ncbi.py
python adim3_ozellik.py
python adim4_excel.py
python adim5_grafik.py
```

## Veri Kaynağı ve Atıf

- **Aksoylu, T., & Türktaş, M. (2025).** *DNA methylation orchestrates secondary metabolite biosynthesis and transport in Papaver somniferum.* **PLOS ONE**, 20(8), e0329855. [https://doi.org/10.1371/journal.pone.0329855](https://doi.org/10.1371/journal.pone.0329855) — Supplementary Information: **S5 File** (`journal.pone.0329855.s012.xlsx`).
- **Ikai, A. (1980).** Thermostability and aliphatic index of globular proteins. *Journal of Biochemistry*, 88(6), 1895–1898.
