# Biyoinformatik Portföy Projeleri

Bitki moleküler biyolojisi ve omik veri analizi alanında geliştirilmiş, tekrarlanabilir Python iş akışlarını içeren iki biyoinformatik projesi.

## Projeler

| # | Proje | Organizmalar & Veri Kaynağı | Temel Araçlar ve Yöntemler | Öne Çıkan Çıktılar |
|---|---|---|---|---|
| 1 | **[01-poppy-protparam](01-poppy-protparam/)** | *Papaver somniferum* (Aksoylu & Türktaş, *PLOS ONE* 2025 — Ek Dosya S5) | NCBI E-utilities (`Bio.Entrez`), Biopython `ProtParam`, Kruskal-Wallis + BH-FDR + Dunn post-hoc, Matplotlib | [Excel Raporu](01-poppy-protparam/cikti/hashas_gen_aileleri_protparam.xlsx) · [Özet PDF](01-poppy-protparam/cikti/sunum_ozeti.pdf) |
| 2 | **[02-sra-qc-rnaseq](02-sra-qc-rnaseq/)** | *Papaver somniferum* (`PRJNA1227149` / `SRP566503`) & *Arabidopsis thaliana* (`PRJNA1418118`) | NCBI SRA (`Bio.Entrez`, `sra-tools`), `fastp` QC, `salmon` (TAIR10) TPM sayımı, $\log_2\text{FC}$ analizi | [SRA Meta Veri](02-sra-qc-rnaseq/parca1_hashas_sra/srp566503_metadata.xlsx) · [RNA-seq Sonuç](02-sra-qc-rnaseq/parca2_arabidopsis_rnaseq/arabidopsis_rnaseq_sonuc.xlsx) · [Özet PDF](02-sra-qc-rnaseq/sra_omik_ozet.pdf) |

---

## Sonuç Önizlemeleri

### 1. Haşhaşta Promotör Metilasyonu Değişen Gen Ailelerinin Protein Karakterizasyonu
![Haşhaş gen aileleri ProtParam kutu grafikleri](01-poppy-protparam/cikti/kutu_grafikleri.png)

### 2. *Arabidopsis thaliana* Uçtan Uca RNA-seq Transkriptom Analizi
![Arabidopsis RNA-seq TPM ve WT vs gasa3 mutant karşılaştırması](02-sra-qc-rnaseq/parca2_arabidopsis_rnaseq/arabidopsis_rnaseq_grafik.png)

---

## Depo Yapısı

```text
bioinformatics-projects/
├── 01-poppy-protparam/            # Proje 1: NCBI E-utilities + ProtParam + parametrik olmayan istatistik
│   ├── adim1_veri.py ... adim5_grafik.py, ozet_word.py
│   ├── cikti/                     # Küçük CSV tabloları, Excel raporu, kutu grafiği (PNG), özet PDF
│   └── README.md
├── 02-sra-qc-rnaseq/              # Proje 2: SRA meta veri + fastp QC + salmon RNA-seq TPM
│   ├── parca1_hashas_sra/         # PRJNA1227149 / SRP566503 meta veri ve fastp QC
│   ├── parca2_arabidopsis_rnaseq/ # PRJNA1418118 RNA-seq (fastp + salmon + TPM/log2FC)
│   ├── ozet_sra_omik.py, sra_omik_ozet.pdf
│   └── README.md
├── requirements.txt
└── .gitignore
```

## Kurulum

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

NCBI E-utilities sorguları için e-posta adresinizi ortam değişkeni olarak tanımlayın:

```bash
export NCBI_EMAIL="ornek@mail.com"
```

> **Not:** Büyük ham dizileme dosyaları (`*.fastq*`, `*.sra`), referans transkriptom indeksleri (`referans/`, `salmon_quant/`) ve harici araç ikilileri (`tools/`) `.gitignore` ile depo dışında tutulmuştur. Her alt projenin yeniden çalıştırılma adımları ilgili klasördeki `README.md` dosyasında açıklanmıştır.

## Veri Kaynakları ve Atıflar

- **Aksoylu, T., & Türktaş, M. (2025).** *DNA methylation orchestrates secondary metabolite biosynthesis and transport in Papaver somniferum.* **PLOS ONE**, 20(8), e0329855. [https://doi.org/10.1371/journal.pone.0329855](https://doi.org/10.1371/journal.pone.0329855) (PMCID: `PMC12377628`)
- **NCBI BioProject `PRJNA1227149` (SRA Study `SRP566503`):** *Papaver somniferum* (Ofis 1, Ofis NP, Ofis 96) gövde ve kapsül Bisulfite-Seq verileri.
- **NCBI BioProject `PRJNA1418118`:** *Arabidopsis thaliana* 24 günlük yaprak RNA-seq verileri (WT ve *gasa3* mutantı).
- **Ensembl Plants (TAIR10):** *Arabidopsis thaliana* referans cDNA transkriptomu (`Arabidopsis_thaliana.TAIR10.cdna.all.fa.gz`).
