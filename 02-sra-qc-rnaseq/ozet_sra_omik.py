"""Tek sayfalık SRA + Transkriptom (Omik) özet belgesini Word (.docx) olarak üretir."""
from pathlib import Path

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

PROJE = Path(__file__).resolve().parent
CIKTI = PROJE / "sra_omik_ozet.docx"
GRAFIK = PROJE / "parca2_arabidopsis_rnaseq/arabidopsis_rnaseq_grafik.png"
MAVI = RGBColor(0x30, 0x54, 0x96)
FONT, BOYUT = "Arial", 8.8

doc = Document()
for s in doc.sections:
    s.page_height, s.page_width = Cm(29.7), Cm(21.0)
    s.top_margin = s.bottom_margin = Cm(1.0)
    s.left_margin = s.right_margin = Cm(1.5)

st = doc.styles["Normal"]
st.font.name, st.font.size = FONT, Pt(BOYUT)
st.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
st.paragraph_format.space_after = Pt(1)
st.paragraph_format.line_spacing = 1.0


def baslik(metin, boyut=10.5):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(5)
    p.paragraph_format.space_after = Pt(2)
    r = p.add_run(metin)
    r.bold, r.font.size, r.font.color.rgb = True, Pt(boyut), MAVI
    pPr = p._p.get_or_add_pPr()
    bdr = OxmlElement("w:pBdr")
    alt = OxmlElement("w:bottom")
    for k, v in {"w:val": "single", "w:sz": "4", "w:space": "1", "w:color": "305496"}.items():
        alt.set(qn(k), v)
    bdr.append(alt)
    pPr.append(bdr)


def zengin(p, metin):
    for i, parca in enumerate(metin.split("**")):
        if parca:
            p.add_run(parca).bold = (i % 2 == 1)


def madde(metin):
    p = doc.add_paragraph(style="List Bullet")
    p.paragraph_format.space_after = Pt(1)
    p.paragraph_format.left_indent = Cm(0.5)
    zengin(p, metin)


def golge(hucre, renk):
    tcPr = hucre._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear"); shd.set(qn("w:color"), "auto"); shd.set(qn("w:fill"), renk)
    tcPr.append(shd)


def tablo_ekle(satirlar, genislikler):
    t = doc.add_table(rows=len(satirlar), cols=len(satirlar[0]))
    t.style = "Table Grid"
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    t.autofit = False
    for i, satir in enumerate(satirlar):
        for j, metin in enumerate(satir):
            h = t.cell(i, j)
            h.text = ""
            r = h.paragraphs[0].add_run(metin)
            r.font.size = Pt(8.2)
            if i == 0:
                r.bold, r.font.color.rgb = True, RGBColor(0xFF, 0xFF, 0xFF)
                golge(h, "305496")
            elif j == 0:
                r.bold = True
    for j, w in enumerate(genislikler):
        t.columns[j].width = w
        for satir in t.rows:
            satir.cells[j].width = w


# ---------------------------------------------------------------- içerik
p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = p.add_run("NCBI SRA Ham Veri Çekme, Kalite Kontrolü ve Transkriptom (RNA-seq) Uygulaması")
r.bold, r.font.size, r.font.color.rgb = True, Pt(12.5), MAVI

p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = p.add_run("Parça 1: Haşhaş Kapsül Bisulfite-Seq (PRJNA1227149)  •  Parça 2: Arabidopsis RNA-Seq (PRJNA1418118)  •  Muhammed Metehan Yılmaz")
r.italic, r.font.size = True, Pt(8.5)

baslik("Amaç ve Kapsam")
p = doc.add_paragraph()
zengin(p, "Bu çalışmada NCBI SRA (Sequence Read Archive) hiyerarşisini (**BioProject → BioSample → Experiment → Run/SRR**) "
          "ve ham dizileme (FASTQ) iş akışını uygulamalı olarak öğrenmek amacıyla iki aşamalı bir omik boru hattı kurulmuştur: "
          "**(1)** Aksoylu & Türktaş (PLOS ONE, 2025) makalesindeki Ofis 1 ve Ofis NP kapsüllerinin ham Bisulfite-Seq verilerinin "
          "çekilmesi ve kalite kontrolü; **(2)** model bitki Arabidopsis thaliana RNA-seq verisi üzerinde uçtan uca "
          "transkriptom sayımı (TPM) ve grup karşılaştırması.")

baslik("Parça 1: Haşhaş Ofis 1 ve Ofis NP Kapsül SRA Verisi (PRJNA1227149 / SRP566503)")
madde("Bio.Entrez ile **SRP566503** projesindeki 17 kaydın tamamının meta verisi (çeşit, doku, okuma sayısı, boyut) "
      "otomatik çekilip Excel'e aktarıldı. Ofis 1 (morfin, 3 tekrar) ve Ofis NP (noskapin, 2 tekrar) kapsül kayıtları belirlendi.")
madde("**sra-tools (fastq-dump)** ile Ofis 1 kapsül (**SRR36641164**) ve Ofis NP kapsül (**SRR36641182**) örneklerinden "
      "100.000'er çift uçlu okuma (örnek başına 200.000 okuma) indirilip **fastp** ile kalite kontrolü ve adaptör temizliği yapıldı.")

tablo_ekle(
    [
        ("SRR", "Örnek (Kapsül)", "Ham Okuma", "Temiz Okuma", "Geçen (%)", "Temiz Q30 (%)", "Temiz GC (%)", "Adaptör Kırpılan"),
        ("SRR36641164", "Ofis 1 (Morfin)", "200.000", "199.156", "%99,58", "%92,26", "%24,72", "15.986"),
        ("SRR36641182", "Ofis NP (Noskapin)", "200.000", "199.276", "%99,64", "%92,51", "%24,51", "12.644"),
    ],
    [Cm(2.3), Cm(3.3), Cm(2.0), Cm(2.1), Cm(1.9), Cm(2.2), Cm(2.0), Cm(2.2)],
)

p = doc.add_paragraph()
p.paragraph_format.space_before = Pt(2)
zengin(p, "**Biyolojik gözlem:** Her iki örnekte Q30 > %92 ile dizileme kalitesi yüksektir. GC oranının normal bitki DNA'sına "
          "(~%35–42) göre düşük (~%24,5) çıkması hata değil, **bisülfit işleminin metillenmemiş sitozinleri (C) timine (T) "
          "dönüştürmesinin** beklenen imzasıdır.")

baslik("Parça 2: Arabidopsis thaliana Uçtan Uca Transkriptom (RNA-seq) Analizi (PRJNA1418118)")
madde("**PRJNA1418118** projesinden 24 günlük yapraklara ait 2 yabanıl tip (**WT**: SRR37083185, SRR37083184) ve 2 **gasa3 mutantı** "
      "(SRR37083181, SRR37083180) örneği (örnek başına 200.000 okuma) çekilip **fastp** ile temizlendi.")
madde("**salmon (v1.10.0)** ile Arabidopsis TAIR10 referans transkriptomuna (48.258 transkript) eşlenerek gen düzeyinde "
      "ifade değerleri (**TPM**) ve **log2FC (Mutant/WT)** hesaplandı.")

tablo_ekle(
    [
        ("SRR", "Örnek", "Grup", "Temiz Okuma", "Temiz Q30 (%)", "Temiz GC (%)", "Salmon Eşleme (%)"),
        ("SRR37083185 / 84", "WT_Rep1 & Rep2", "WT", "199.644 / 199.623", "%93,03 / %92,96", "%38,25 / %38,13", "%56,91 / %56,75"),
        ("SRR37083181 / 80", "Mutant_Rep1 & Rep2", "gasa3", "199.454 / 199.476", "%92,78 / %92,89", "%37,21 / %37,86", "%55,18 / %56,77"),
    ],
    [Cm(2.9), Cm(3.1), Cm(1.5), Cm(2.9), Cm(2.5), Cm(2.5), Cm(2.6)],
)

p = doc.add_paragraph()
p.paragraph_format.space_before = Pt(2)
zengin(p, "**Biyolojik doğrulama:** RNA-seq verisinde GC oranı normal bitki mRNA düzeyindedir (~%38). Yaprak örneklerinde en yüksek "
          "ifade (TPM) gösteren genlerin **psbM, psaJ, psaI, PSBR, LHB1B2, atpE** gibi fotosentez/kloroplast genleri olması "
          "transkriptom sayımının biyolojik olarak doğru çalıştığını göstermektedir.")

p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
p.paragraph_format.space_before = Pt(3)
p.add_run().add_picture(str(GRAFIK), width=Cm(13.2))

baslik("Sınırlılıklar ve Donanım Notu")
madde("Haşhaş Bisulfite-Seq tam dosyaları 3,2–3,6 GB büyüklüğünde olup 2,7 Gb'lık haşhaş genomuna tam hizalama sunucu (HPC) "
      "gerektirdiğinden, kişisel bilgisayarda iş akışını kurmak ve doğrulamak amacıyla örnek alt kümeler (100k–200k okuma) kullanılmıştır.")
madde("Parça 2'de grup başına 2 tekrar kullanıldığından istatistiksel p-değeri yerine tanımlayıcı **log2FC** hesaplanmıştır; "
      "aynı boru hattı tam dosyalarda ve DESeq2/edgeR ile tüm tekrarlara doğrudan uygulanabilir.")

doc.save(CIKTI)
print(f"Kaydedildi: {CIKTI}")
