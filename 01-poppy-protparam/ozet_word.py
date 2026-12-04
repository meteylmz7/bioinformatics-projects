"""Tek sayfalık sunum özetini Word (.docx) olarak üretir; PDF'e LibreOffice ile çevrilir."""
from pathlib import Path

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

CIKTI = Path("cikti/sunum_ozeti.docx")
MAVI = RGBColor(0x30, 0x54, 0x96)
FONT, BOYUT = "Arial", 9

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


def baslik(metin, boyut=11):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(5)
    p.paragraph_format.space_after = Pt(2)
    r = p.add_run(metin)
    r.bold, r.font.size, r.font.color.rgb = True, Pt(boyut), MAVI
    # alt çizgi (paragraf kenarlığı)
    pPr = p._p.get_or_add_pPr()
    bdr = OxmlElement("w:pBdr")
    alt = OxmlElement("w:bottom")
    for k, v in {"w:val": "single", "w:sz": "4", "w:space": "1", "w:color": "305496"}.items():
        alt.set(qn(k), v)
    bdr.append(alt)
    pPr.append(bdr)


def zengin(p, metin):
    """**kalın** işaretli metni paragrafa ekler."""
    for i, parca in enumerate(metin.split("**")):
        if parca:
            p.add_run(parca).bold = (i % 2 == 1)


def madde(metin, numarali=False):
    p = doc.add_paragraph(style="List Number" if numarali else "List Bullet")
    p.paragraph_format.space_after = Pt(1)
    p.paragraph_format.left_indent = Cm(0.5)
    zengin(p, metin)


def golge(hucre, renk):
    tcPr = hucre._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear"); shd.set(qn("w:color"), "auto"); shd.set(qn("w:fill"), renk)
    tcPr.append(shd)


# ---------------------------------------------------------------- içerik
p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = p.add_run("Haşhaşta Promotör Metilasyonu Değişen Gen Ailelerinin Fizikokimyasal Karşılaştırması")
r.bold, r.font.size, r.font.color.rgb = True, Pt(13), MAVI
p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = p.add_run("Veri: Aksoylu & Türktaş, PLOS ONE (2025), Ek Dosya S5  •  Muhammed Metehan Yılmaz")
r.italic, r.font.size = True, Pt(9)

baslik("Amaç")
p = doc.add_paragraph()
zengin(p, "S5 ek dosyasında gövdede promotör metilasyonu değişen genler arasından 5 aile (ABC, P450, F-box, PPR, WRKY) "
          "seçilmiş, NCBI E-utilities API ile protein dizileri otomatik olarak çekilmiş ve bu ailelerin proteinleri "
          "fizikokimyasal özellikler açısından karşılaştırılmıştır. **Metilasyon protein yapısını değiştirmez; bu "
          "çalışmada metilasyonla ilişkilendirilen gen setinin kendisi karakterize edilmektedir.**")

baslik("İş Akışı")
satirlar = [
    ("Adım", "Yöntem", "Sonuç"),
    ("1. Veri", "S5'in 3 sayfası; (LOC…) regex ile ayıklandı; aile filtresi uygulandı",
     "87 satır, 64 benzersiz gen (F-box 30, PPR 20, P450 7, ABC 4, WRKY 3)"),
    ("2. NCBI", "Bio.Entrez elink (gen → RefSeq protein) + efetch; 0.4 sn bekleme",
     "64/64 başarılı; en uzun izoform seçildi"),
    ("3. ProtParam", "Biopython: MW, pI, GRAVY, instability, aromaticity; alifatik indeks (Ikai, 1980) kodlandı",
     "Expasy ProtParam ile 3 protein doğrulandı (birebir uyum)"),
    ("4. İstatistik", "Benzersiz genler üzerinden Kruskal-Wallis + BH-FDR + Dunn (F-box, PPR, P450)",
     "Excel çıktısı + kutu grafikleri"),
]
t = doc.add_table(rows=len(satirlar), cols=3)
t.style = "Table Grid"
t.alignment = WD_TABLE_ALIGNMENT.CENTER
t.autofit = False
for i, satir in enumerate(satirlar):
    for j, metin in enumerate(satir):
        h = t.cell(i, j)
        h.text = ""
        r = h.paragraphs[0].add_run(metin)
        r.font.size = Pt(8.5)
        if i == 0:
            r.bold, r.font.color.rgb = True, RGBColor(0xFF, 0xFF, 0xFF)
            golge(h, "305496")
        elif j == 0:
            r.bold = True
for j, w in enumerate([Cm(2.3), Cm(8.3), Cm(7.2)]):
    t.columns[j].width = w                      # sütun ızgarası (LibreOffice bunu okur)
    for satir in t.rows:
        satir.cells[j].width = w

baslik("Bulgular")
for m in [
    "**ABC, GRAVY değeri pozitif olan tek ailedir** (+0.09; ABCE hariç +0.16): zar taşıyıcısı olmalarıyla uyumludur. "
    "İstisna olan ABCE (−0.11) transmembran bölgesi bulunmayan, çözünür bir ABC proteinidir.",
    "**P450'ler ER zarına bağlı olmalarına rağmen negatif GRAVY gösterir** (−0.22): zara tek N-terminal heliksle "
    "tutunurlar, gövdeleri sitozoldedir. GRAVY tek başına her zar proteinini yakalayamaz.",
    "**Kararlılık (Instability index > 40):** WRKY 3/3 (52.7) ve F-box 21/30 (44.2) kararsız sınıfındadır; PPR en "
    "kararlı ailedir (34.2; 1/20). F-box ile PPR arasındaki fark anlamlıdır (FDR ≈ 2×10⁻⁶).",
    "**PPR'ler pI açısından ayrışmaz** (p = 0.98) ancak **en uzun ailedir** (~683 aa; F-box ve P450'den anlamlı "
    "düzeyde uzun), muhtemelen tekrarlayan PPR motifleri nedeniyle.",
    "**Aromatiklik (Aromaticity):** F-box > PPR (0.116'ya karşılık 0.085; FDR ≈ 2×10⁻⁶). Nedeni bu veriyle gösterilemez.",
    "**WRKY** en hidrofilik (−0.68) ve alifatik indeksi en düşük (55.0) ailedir: çekirdek transkripsiyon "
    "faktörlerinin tipik profiliyle uyumludur.",
]:
    madde(m)
p = doc.add_paragraph()
p.paragraph_format.space_before = Pt(2)
zengin(p, "**Sonuç:** ABC'nin hidrofobik, WRKY'nin ise hidrofilik profili hücresel konumlarıyla uyumludur; P450 örneği "
          "GRAVY değerinin zar ilişkisini tek başına gösteremediğini ortaya koymaktadır.")

p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
p.paragraph_format.space_before = Pt(3)
p.add_run().add_picture("cikti/kutu_grafikleri.png", width=Cm(11.6))

baslik("Sınırlılıklar")
for m in [
    "ABC (n=4) ve WRKY (n=3) grupları küçük olduğu için test yapılmamış, yalnızca tanımlayıcı istatistikler verilmiştir. "
    "ABC grubu S4 ek dosyasındaki 82 gen ile genişletilebilir.",
    "S5 dosyasında LOC etiketi bulunmayan 12 benzersiz tanım (9'u PPR) kesin Gene ID eşleştirmesi yapılamadığı için "
    "analiz dışı bırakılmıştır; bu kayıtlar tekrar değildir.",
    "Hücresel konumlar hesaplanmamış, literatüre dayandırılmıştır. Kararlılık indeksi in vitro bir tahmindir.",
    "LOC113346947 (P450, 192 aa) kısmi bir dizi olabilir. LOC113349912 aynı karşılaştırmada hem hipo- hem hipermetiledir "
    "(olası açıklama: promotörde birden fazla DMR bulunması; S5 ile doğrulanamaz).",
]:
    madde(m, numarali=True)

baslik("Önerilen Sonraki Adımlar")
for m in [
    "ABC ailesinin S4 ek dosyası ile genişletilmesi (n=4 → 82).",
    "Transmembran ve hücresel konum tahmini (DeepTMHMM, DeepLoc) eklenerek konum uyumunun doğrudan test edilmesi.",
    "Gen ifade verisi mevcutsa metilasyon yönü (hipo/hiper) ile birlikte değerlendirilmesi.",
]:
    madde(m)

doc.save(CIKTI)
print(f"Kaydedildi: {CIKTI}")
