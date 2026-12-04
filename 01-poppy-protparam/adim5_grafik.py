"""
Adım 5: Aile karşılaştırması için kutu grafikleri.
Girdi : cikti/adim1_genler.csv, cikti/adim3_ozellikler.csv
Çıktı : cikti/kutu_grafikleri.png  (+ Excel'e "Grafikler" sayfası olarak eklenir)

Not: n küçük olduğu için (ABC 4, WRKY 3) kutunun üstüne her gen ayrı nokta olarak çizilir;
okuyucu 3 noktalık bir "kutunun" ne kadar az veriye dayandığını görebilsin.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")                      # ekran olmadan dosyaya çiz
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from openpyxl import load_workbook
from openpyxl.drawing.image import Image

CIKTI = Path("cikti")
PNG = CIKTI / "kutu_grafikleri.png"
EXCEL = CIKTI / "hashas_gen_aileleri_protparam.xlsx"

AILE_SIRASI = ["ABC", "P450", "F-box", "PPR", "WRKY"]
RENK = {"ABC": "#c0504d", "P450": "#f79646", "F-box": "#4f81bd", "PPR": "#9bbb59", "WRKY": "#8064a2"}
PANELLER = [  # (sütun, başlık, referans çizgisi, çizgi etiketi)
    ("GRAVY", "GRAVY (+ hidrofobik)", 0, "0"),
    ("instability_index", "Instability index", 40, "40 (kararsız eşiği)"),
    ("uzunluk_aa", "Uzunluk (aa)", None, None),
    ("aromaticity", "Aromaticity", None, None),
]


def main():
    genler = pd.read_csv(CIKTI / "adim1_genler.csv").drop_duplicates("LOC")   # benzersiz gen
    df = pd.read_csv(CIKTI / "adim3_ozellikler.csv").merge(genler[["LOC", "aile", "aciklama"]], on="LOC")
    abce = df["aciklama"].str.contains("ABC transporter E family")

    fig, eksenler = plt.subplots(2, 2, figsize=(11, 8))
    rng = np.random.default_rng(0)        # noktaları yatayda hafif dağıtmak için; tohum sabit -> hep aynı grafik
    for ax, (sutun, baslik, ref, ref_etiket) in zip(eksenler.flat, PANELLER):
        veriler = [df.loc[df["aile"] == a, sutun] for a in AILE_SIRASI]
        kutu = ax.boxplot(veriler, patch_artist=True, widths=0.55, showfliers=False)
        for parca, aile in zip(kutu["boxes"], AILE_SIRASI):
            parca.set_facecolor(RENK[aile]); parca.set_alpha(0.35)
        for i, aile in enumerate(AILE_SIRASI, 1):
            alt = df[df["aile"] == aile]
            x = i + rng.uniform(-0.12, 0.12, len(alt))
            ax.scatter(x, alt[sutun], s=18, color=RENK[aile], edgecolor="black", linewidth=0.4, zorder=3)
            # ABCE'yi ayrı işaretle (çözünür ABC; ABC ortalamasını aşağı çeken uç değer)
            m = (alt.index.isin(df[abce].index))
            if m.any():
                ax.scatter(x[m], alt.loc[m, sutun], s=70, facecolor="none", edgecolor="black",
                           linewidth=1.2, zorder=4, label="ABCE (çözünür ABC)")
        if ref is not None:
            ax.axhline(ref, ls="--", lw=0.9, color="grey", label=ref_etiket)
        ax.set_xticks(range(1, len(AILE_SIRASI) + 1))
        ax.set_xticklabels([f"{a}\n(n={(df['aile'] == a).sum()})" for a in AILE_SIRASI])
        ax.set_title(baslik)
        ax.grid(axis="y", alpha=0.3)
        ax.legend(fontsize=8, loc="best")

    fig.suptitle("Promotor metilasyonu değişen gen ailelerinin protein özellikleri (benzersiz gen, n=64)",
                 fontsize=12)
    fig.text(0.5, 0.005, "Not: ABC (n=4) ve WRKY (n=3) yalnızca tanımlayıcıdır; istatistik testi "
             "F-box, PPR, P450 arasında yapıldı.", ha="center", fontsize=8, style="italic")
    fig.tight_layout(rect=(0, 0.02, 1, 0.97))
    fig.savefig(PNG, dpi=200)
    print(f"Kaydedildi: {PNG}")

    # Excel'e "Grafikler" sayfası olarak ekle
    wb = load_workbook(EXCEL)
    if "Grafikler" in wb.sheetnames:
        del wb["Grafikler"]
    ws = wb.create_sheet("Grafikler")
    img = Image(PNG)
    img.width, img.height = img.width // 2.5, img.height // 2.5   # 200 dpi görüntüyü Excel'de makul boyuta indir
    ws.add_image(img, "A1")
    wb.save(EXCEL)
    print(f"Excel'e eklendi: {EXCEL} -> 'Grafikler' sayfası")


if __name__ == "__main__":
    main()
