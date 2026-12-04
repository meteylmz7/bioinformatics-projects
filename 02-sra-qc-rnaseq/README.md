# 02 — NCBI SRA Ham Veri Çekme, Kalite Kontrolü (QC) ve Uçtan Uca RNA-seq Analizi

## Amaç ve Kapsam

Bu proje, NCBI SRA (Sequence Read Archive) veri hiyerarşisini (**BioProject → SRA Study → BioSample → Experiment → Run/SRR**) ve ham dizileme (FASTQ) iş akışlarını iki tamamlayıcı uygulama üzerinden kurar:

1. **Parça 1 (`parca1_hashas_sra/`):** *Papaver somniferum* (haşhaş) kapsül ve gövde Bisulfite-Seq projesinin (`PRJNA1227149` / `SRP566503`) tüm SRA meta verilerinin otomatik çekilmesi ve Ofis 1 ile Ofis NP kapsül okumalarında `fastp` kalite kontrolü.
2. **Parça 2 (`parca2_arabidopsis_rnaseq/`):** Model bitki *Arabidopsis thaliana* (`PRJNA1418118`) yaprak RNA-seq verilerinde (WT vs *gasa3* mutantı) uçtan uca kalite kontrolü (`fastp`), referans transkriptoma hizalama-serbest sayım (`salmon`, TAIR10), gen düzeyinde TPM özetlemesi ve $\log_2\text{FC}$ karşılaştırması.

Tek sayfalık özet rapora buradan ulaşabilirsiniz: [sra_omik_ozet.pdf](sra_omik_ozet.pdf)

---

## Parça 1: Haşhaş Kapsül Bisulfite-Seq Meta Veri ve `fastp` QC (`PRJNA1227149` / `SRP566503`)

- **Meta veri çekme (`parca1_hashas_sra/adim1_sra_metadata.py`):** `Bio.Entrez` ile `SRP566503` altındaki 17 SRA kaydının tamamı (çeşit, doku, strateji, dizileme tipi, okuma sayısı ve dosya boyutu) çekilerek [`srp566503_metadata.csv`](parca1_hashas_sra/srp566503_metadata.csv) ve [`srp566503_metadata.xlsx`](parca1_hashas_sra/srp566503_metadata.xlsx) dosyalarına aktarıldı.
- **Ham veri indirme ve QC (`parca1_hashas_sra/adim2_sra_indir_ve_qc.py`):** `fastq-dump` ile Ofis 1 kapsül (`SRR36641164`) ve Ofis NP kapsül (`SRR36641182`) örneklerinden 100.000'er çift uçlu okuma (örnek başına 200.000 tekil okuma) indirilip `fastp` ile temizlendi ([`parca1_qc_ozet.xlsx`](parca1_hashas_sra/parca1_qc_ozet.xlsx)).

| SRR | Örnek (Kapsül) | Ham Okuma | Temiz Okuma | Geçen (%) | Ham Q30 (%) | Temiz Q30 (%) | Temiz GC (%) | Duplikasyon (%) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `SRR36641164` | Ofis 1 (Morfin) | 200.000 | 199.156 | 99,58 | 92,01 | 92,26 | 24,72 | 29,22 |
| `SRR36641182` | Ofis NP (Noskapin) | 200.000 | 199.276 | 99,64 | 92,34 | 92,51 | 24,51 | 27,35 |

> **Biyolojik Gözlem:** Q30 > %92 ile dizileme kalitesi yüksektir. GC oranının tipik bitki DNA'sına (~%35–42) göre düşük (~%24,5) ölçülmesi hata değil, **bisülfit işleminin metillenmemiş sitozinleri (C) timine (T) dönüştürmesinin** beklenen imzasıdır.

---

## Parça 2: *Arabidopsis thaliana* Uçtan Uca RNA-seq Analizi (`PRJNA1418118`)

- **İş akışı (`parca2_arabidopsis_rnaseq/adim3_arabidopsis_rnaseq.py`):** 24 günlük *A. thaliana* yapraklarına ait 2 yabanıl tip (`WT_Rep1`: `SRR37083185`, `WT_Rep2`: `SRR37083184`) ve 2 *gasa3* mutantı (`Mutant_Rep1`: `SRR37083181`, `Mutant_Rep2`: `SRR37083180`) örneğinden 200.000'er tek uçlu okuma indirilip `fastp` ile temizlendi, `salmon` (v1.10.0) ile **TAIR10** cDNA transkriptomuna (48.258 transkript) sayıldı ve transkript TPM değerleri gen düzeyinde toplanarak [`arabidopsis_rnaseq_sonuc.xlsx`](parca2_arabidopsis_rnaseq/arabidopsis_rnaseq_sonuc.xlsx) üretildi.

| SRR | Örnek | Grup | Temiz Okuma | Geçen (%) | Temiz Q30 (%) | Temiz GC (%) | Salmon Eşleme (%) |
|---|---|---|---:|---:|---:|---:|---:|
| `SRR37083185` | WT_Rep1 | WT | 199.644 | 99,82 | 93,03 | 38,25 | 56,91 |
| `SRR37083184` | WT_Rep2 | WT | 199.623 | 99,81 | 92,96 | 38,13 | 56,75 |
| `SRR37083181` | Mutant_Rep1 | *gasa3* | 199.454 | 99,73 | 92,78 | 37,21 | 55,18 |
| `SRR37083180` | Mutant_Rep2 | *gasa3* | 199.476 | 99,74 | 92,89 | 37,86 | 56,77 |

> **Biyolojik Doğrulama:** RNA-seq verisinde GC oranı beklenen bitki mRNA düzeyindedir (~%38). Yaprak örneklerinde en yüksek ifade (TPM) gösteren genlerin `psbM`, `psaJ`, `rpl32`, `psaI`, `ndhC`, `atpE`, `PSBR` ve `LHB1B2` gibi fotosentez ve kloroplast genleri olması transkriptom sayımının biyolojik olarak tutarlı çalıştığını doğrulamaktadır.

![Arabidopsis thaliana RNA-seq sonuç grafiği](parca2_arabidopsis_rnaseq/arabidopsis_rnaseq_grafik.png)

---

## Sınırlılıklar ve Donanım Notu

- Haşhaş Bisulfite-Seq tam dosyaları örnek başına 3,2–4,0 GB büyüklüğünde olup 2,7 Gb'lık haşhaş genomuna tam hizalama yüksek bellekli sunucu (HPC) gerektirdiğinden, yerel iş akışını kurmak ve doğrulamak için 100k–200k okuma alt kümeleri kullanılmıştır.
- Parça 2'de grup başına 2 biyolojik tekrar bulunduğu için istatistiksel $p$-değeri yerine tanımlayıcı $\log_2\text{FC}$ hesaplanmıştır; aynı boru hattı tam FASTQ dosyaları ve `DESeq2`/`edgeR` ile genişletilebilir.

## Yeniden Çalıştırma

### Gereksinimler
- Python bağımlılıkları: `pip install -r ../requirements.txt`
- Sistem `PATH`'inde (veya `02-sra-qc-rnaseq/tools/` altında) kurulu harici araçlar:
  - `sra-tools` (`fastq-dump`)
  - `fastp`
  - `salmon`
- Parça 2 için Ensembl Plants'ten `Arabidopsis_thaliana.TAIR10.cdna.all.fa.gz` dosyasının `parca2_arabidopsis_rnaseq/referans/` klasörüne indirilmesi gerekir.

### Çalıştırma Komutları

```bash
export NCBI_EMAIL="ornek@mail.com"

# Parça 1: Haşhaş SRA meta veri ve fastp QC
python parca1_hashas_sra/adim1_sra_metadata.py
python parca1_hashas_sra/adim2_sra_indir_ve_qc.py

# Parça 2: Arabidopsis RNA-seq (indeksleme + indirme + fastp + salmon + grafik)
python parca2_arabidopsis_rnaseq/adim3_arabidopsis_rnaseq.py
```

## Veri Kaynakları ve Atıflar

- **Aksoylu, T., & Türktaş, M. (2025).** *DNA methylation orchestrates secondary metabolite biosynthesis and transport in Papaver somniferum.* **PLOS ONE**, 20(8), e0329855. [https://doi.org/10.1371/journal.pone.0329855](https://doi.org/10.1371/journal.pone.0329855) — **NCBI BioProject:** [`PRJNA1227149`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1227149) / **SRA Study:** `SRP566503`.
- **NCBI BioProject [`PRJNA1418118`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1418118):** *Arabidopsis thaliana* 24 günlük yaprak RNA-seq verileri (WT: `SRR37083185`, `SRR37083184`; *gasa3* mutantı: `SRR37083181`, `SRR37083180`).
- **Ensembl Plants (TAIR10):** *Arabidopsis thaliana* cDNA referans transkriptomu (`Arabidopsis_thaliana.TAIR10.cdna.all.fa.gz`).
