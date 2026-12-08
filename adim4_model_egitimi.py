"""
ADIM 4 — Random Forest modeli
=============================

NE YAPAR?
    Adım 3'teki eğitim verisiyle (ClinVar'da zararlı / zararsız olduğu bilinen
    mutasyonlar) Random Forest modelini eğitir ve ne kadar başarılı olduğunu ölçer.

ANA MODEL:
    Model A: sadece evrimsel korunum özellikleri + mutasyon türü

KARŞILAŞTIRMALAR:
    Model B: Model A + yardımcı ölçüler (BLOSUM62, Grantham, hidrofobiklik, yük).
             Yardımcı ölçülerin korunuma ne kadar katkı yaptığını görmek için.
    Sadece aa_korunum: makine öğrenmesi kullanmadan, sadece korunum skoruna bakan
             basit yöntem. Makine öğrenmesinin ne kattığını görmek için.

BAŞARI NASIL ÖLÇÜLÜYOR? (5 katlı çapraz doğrulama)
    Veri 5 parçaya bölünür. Model 4 parçayla eğitilip kalan 1 parçada test edilir,
    bu 5 kez tekrarlanır. Böylece her mutasyon, onu hiç görmemiş bir modelle
    tahmin edilmiş olur.
    Önemli kural: aynı kodondaki mutasyonlar hep aynı parçaya konur. Yoksa model
    eğitimde gördüğü pozisyonu testte tanıyıp "ezberden" doğru cevap verebilir.

ÇIKTILAR:
    sonuclar/model_basarisi.csv                başarı tablosu
    sonuclar/capraz_dogrulama_tahminleri.csv   her ClinVar mutasyonu için, onu görmemiş modelin skoru
    sonuclar/roc_egrisi.png                     missense mutasyonlarda ROC eğrisi
    sonuclar/ozellik_onemi.png                  Model A'nın hangi özelliğe ne kadar dayandığı
    sonuclar/<GEN>_risk_skorlari.csv            gendeki olası her mutasyonun risk skoru (Model A)
    modeller/model_A.joblib, model_B.joblib     tüm veriyle eğitilmiş son modeller

KULLANIM:
    python adim4_model_egitimi.py

GEREKSİNİMLER:
    pandas, scikit-learn, matplotlib (ve adım 3'ün çıktısı: sonuclar/egitim_verisi.csv)
"""
import os

import joblib
import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.model_selection import StratifiedGroupKFold

from adim2_korunum_ozellikleri import (KORUNUM_OZELLIKLERI, MODEL_A, MODEL_B,
                                       MUTASYON_TURU, YARDIMCI_OZELLIKLER)

matplotlib.use("Agg")  # grafikleri ekrana değil dosyaya çiz

KLASOR = os.path.dirname(os.path.abspath(__file__))
SONUC_KLASORU = os.path.join(KLASOR, "sonuclar")
MODEL_KLASORU = os.path.join(KLASOR, "modeller")
RASTGELE = 42  # aynı sonuçların tekrar elde edilebilmesi için sabit rastgelelik
MODELLER = {"Model A": MODEL_A, "Model B": MODEL_B}


def yeni_model():
    """Random Forest: 500 karar ağacının oylamasıyla karar veren model."""
    return RandomForestClassifier(
        n_estimators=500,          # ağaç sayısı
        min_samples_leaf=3,        # her yaprakta en az 3 örnek: ezberlemeyi azaltır
        class_weight="balanced",   # az olan sınıfa (zararlı) daha fazla ağırlık ver
        random_state=RASTGELE,
        n_jobs=-1,                 # bilgisayarın bütün çekirdeklerini kullan
    )


# ---------------------------------------------------------------------------
# 1) Çapraz doğrulama
# ---------------------------------------------------------------------------
def capraz_dogrulama(veri, ozellikler):
    """
    Her mutasyon için, onu eğitimde hiç görmemiş bir modelin verdiği
    zararlılık olasılığını (0-1) döndürür.
    """
    X = veri[ozellikler]
    y = veri["etiket"]
    gruplar = veri["gen"] + "_" + veri["kodon_no"].astype(str)  # aynı kodon = aynı grup
    bolme = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=RASTGELE)

    tahmin = np.zeros(len(veri))
    for egitim, test in bolme.split(X, y, gruplar):
        model = yeni_model()
        model.fit(X.iloc[egitim], y.iloc[egitim])
        tahmin[test] = model.predict_proba(X.iloc[test])[:, 1]
    return tahmin


def basari_olc(y, skor, esik=0.5):
    """AUC, doğruluk, duyarlılık (zararlıları yakalama) ve özgüllük (zararsızları doğru bilme)."""
    sonuc = {"n": len(y), "zararli": int(y.sum()), "zararsiz": int((y == 0).sum()),
             "AUC": round(roc_auc_score(y, skor), 3)}
    if esik is not None:
        tahmin = (skor >= esik).astype(int)
        sonuc["dogruluk"] = round((tahmin == y).mean(), 3)
        sonuc["duyarlilik"] = round(tahmin[y == 1].mean(), 3)
        sonuc["ozgulluk"] = round((1 - tahmin[y == 0]).mean(), 3)
    return sonuc


# ---------------------------------------------------------------------------
# 2) Grafikler
# ---------------------------------------------------------------------------
RENK = {"Model B": "#257de0", "Model A": "#f47230", "Sadece aa_korunum": "#00b894"}
YAZI, IKINCIL, CIZGI = "#191919", "#666666", "#e5e5e5"


def grafik_stili(eksen, y_sayi=True):
    virgul = FuncFormatter(lambda deger, _: f"{deger:g}".replace(".", ","))  # 0.2 -> 0,2
    eksen.xaxis.set_major_formatter(virgul)
    if y_sayi:  # y ekseninde sayı yerine özellik adları varsa dokunma
        eksen.yaxis.set_major_formatter(virgul)
    eksen.spines[["top", "right"]].set_visible(False)
    eksen.spines[["left", "bottom"]].set_color(IKINCIL)
    eksen.tick_params(colors=IKINCIL, labelsize=10)
    eksen.grid(color=CIZGI, linewidth=0.8)
    eksen.set_axisbelow(True)


def roc_grafigi(y, skorlar, dosya):
    """Missense mutasyonlarda her yöntemin ROC eğrisi."""
    fig, eksen = plt.subplots(figsize=(6.4, 5.6), dpi=200)
    eksen.plot([0, 1], [0, 1], color=IKINCIL, linewidth=1, linestyle="--")
    eksen.text(0.62, 0.55, "rastgele tahmin", color=IKINCIL, fontsize=9, rotation=38)
    for ad, skor in skorlar.items():
        yp, dp, _ = roc_curve(y, skor)
        auc = f"{roc_auc_score(y, skor):.2f}".replace(".", ",")
        eksen.plot(yp, dp, color=RENK[ad], linewidth=2, label=f"{ad} (AUC {auc})")
    grafik_stili(eksen)
    eksen.set_xlim(0, 1)
    eksen.set_ylim(0, 1.01)
    eksen.set_xlabel("Yanlış alarm oranı (1 − özgüllük)", color=YAZI, fontsize=11)
    eksen.set_ylabel("Zararlıları yakalama oranı (duyarlılık)", color=YAZI, fontsize=11)
    eksen.set_title(f"Missense mutasyonlar, çapraz doğrulama (n = {len(y)})",
                    color=YAZI, fontsize=12, loc="left")
    eksen.legend(frameon=False, loc="lower right", fontsize=10, labelcolor=YAZI)
    fig.tight_layout()
    fig.savefig(dosya)
    plt.close(fig)


def onem_grafigi(model, ozellikler, baslik, dosya):
    """
    Modelin karar verirken her özelliği ne kadar kullandığı (Random Forest'ın
    feature_importances_ değeri). Not: Bu ölçü çok farklı değer alabilen özellikleri
    (ör. grantham) biraz kayırır; korunum skorları ise sadece 6 değer alabiliyor.
    """
    onem = pd.Series(model.feature_importances_, index=ozellikler).sort_values()
    gruplar = {**{o: "Evrimsel korunum" for o in KORUNUM_OZELLIKLERI},
               **{o: "Mutasyon türü" for o in MUTASYON_TURU},
               **{o: "Yardımcı ölçüler" for o in YARDIMCI_OZELLIKLER}}
    grup_rengi = {"Evrimsel korunum": "#257de0", "Mutasyon türü": "#f47230",
                  "Yardımcı ölçüler": "#00b894"}

    fig, eksen = plt.subplots(figsize=(7.2, 5.6), dpi=200)
    eksen.barh(onem.index, onem.values, height=0.6,
               color=[grup_rengi[gruplar[o]] for o in onem.index])
    for i, deger in enumerate(onem.values):
        eksen.text(deger + 0.004, i, f"{deger:.2f}".replace(".", ","),
                   va="center", fontsize=8, color=IKINCIL)
    grafik_stili(eksen, y_sayi=False)
    eksen.grid(axis="y", visible=False)
    eksen.tick_params(axis="y", colors=YAZI)
    eksen.set_xlabel("Önem (toplam = 1)", color=YAZI, fontsize=11)
    eksen.set_title(baslik, color=YAZI, fontsize=12, loc="left")
    kullanilan = {gruplar[o] for o in ozellikler}  # sadece modeldeki grupları göster
    eksen.legend(handles=[Patch(color=renk, label=ad) for ad, renk in grup_rengi.items()
                          if ad in kullanilan],
                 frameon=False, loc="lower right", fontsize=10, labelcolor=YAZI)
    fig.tight_layout()
    fig.savefig(dosya)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 3) Ana akış
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    os.makedirs(MODEL_KLASORU, exist_ok=True)
    veri = pd.read_csv(os.path.join(SONUC_KLASORU, "egitim_verisi.csv"))
    print(f"Eğitim verisi: {len(veri)} mutasyon "
          f"({int(veri.etiket.sum())} zararlı, {int((veri.etiket == 0).sum())} zararsız)\n")

    # --- Çapraz doğrulama tahminleri ---
    skor = {"Sadece aa_korunum": veri["aa_korunum"].values}
    for ad, ozellikler in MODELLER.items():
        skor[ad] = capraz_dogrulama(veri, ozellikler)

    # --- Başarı tablosu: tüm mutasyonlar ve sadece missense ---
    altkumeler = {
        "Tüm mutasyonlar": veri.index,
        "Missense (iki gen)": veri.index[veri.mutasyon_turu == "missense"],
        "Missense BRCA1": veri.index[(veri.mutasyon_turu == "missense") & (veri.gen == "BRCA1")],
        "Missense HBB": veri.index[(veri.mutasyon_turu == "missense") & (veri.gen == "HBB")],
    }
    satirlar = []
    for kume_adi, indeks in altkumeler.items():
        y = veri.loc[indeks, "etiket"]
        for yontem, s in skor.items():
            esik = None if yontem == "Sadece aa_korunum" else 0.5  # basit skorun eşiği yok
            satirlar.append({"veri": kume_adi, "yontem": yontem, **basari_olc(y, s[indeks], esik)})
    basari = pd.DataFrame(satirlar)
    basari.to_csv(os.path.join(SONUC_KLASORU, "model_basarisi.csv"), index=False)
    print(basari.to_string(index=False))

    # --- Çapraz doğrulama skorlarını kaydet (her mutasyon, onu görmemiş modelden) ---
    cv = veri[["gen", "hgvs_c", "hgvs_p", "mutasyon_turu", "clinvar_sinifi", "etiket"]].copy()
    cv["skor_A"] = skor["Model A"].round(3)
    cv["skor_B"] = skor["Model B"].round(3)
    cv.to_csv(os.path.join(SONUC_KLASORU, "capraz_dogrulama_tahminleri.csv"), index=False)

    # --- ROC grafiği (missense) ---
    m = altkumeler["Missense (iki gen)"]
    roc_grafigi(veri.loc[m, "etiket"], {ad: s[m] for ad, s in skor.items()},
                os.path.join(SONUC_KLASORU, "roc_egrisi.png"))

    # --- Son modeller: tüm veriyle eğit ve kaydet ---
    son_modeller = {}
    for ad, ozellikler in MODELLER.items():
        model = yeni_model().fit(veri[ozellikler], veri["etiket"])
        son_modeller[ad] = model
        dosya_adi = "model_A.joblib" if ad == "Model A" else "model_B.joblib"
        joblib.dump({"model": model, "ozellikler": ozellikler},
                    os.path.join(MODEL_KLASORU, dosya_adi), compress=3)
    onem_grafigi(son_modeller["Model A"], MODEL_A, "Model A (ana model): özelliklerin önemi",
                 os.path.join(SONUC_KLASORU, "ozellik_onemi.png"))

    # --- Gendeki olası her mutasyona risk skoru ver ---
    # risk_skoru   : ana model (Model A)
    # risk_skoru_B : karşılaştırma modeli (Model B)
    # ClinVar'daki mutasyonları son model eğitimde gördü; onların skoru iyimser olurdu.
    # Bu yüzden onlar için çapraz doğrulama skoru (onları görmemiş modelin skoru) kullanılır.
    for gen in ["HBB", "BRCA1"]:
        tum = pd.read_csv(os.path.join(SONUC_KLASORU, f"{gen}_mutasyon_ozellikleri.csv"))
        tum["risk_skoru"] = son_modeller["Model A"].predict_proba(tum[MODEL_A])[:, 1].round(3)
        tum["risk_skoru_B"] = son_modeller["Model B"].predict_proba(tum[MODEL_B])[:, 1].round(3)
        tum["skor_kaynagi"] = "son model"

        bilinen = cv[cv.gen == gen].set_index("hgvs_c")
        satir = tum["hgvs_c"].isin(bilinen.index)
        tum.loc[satir, "risk_skoru"] = tum.loc[satir, "hgvs_c"].map(bilinen["skor_A"])
        tum.loc[satir, "risk_skoru_B"] = tum.loc[satir, "hgvs_c"].map(bilinen["skor_B"])
        tum.loc[satir, "skor_kaynagi"] = "capraz dogrulama"
        tum["clinvar_sinifi"] = tum["hgvs_c"].map(bilinen["clinvar_sinifi"])

        tum[["gen", "hgvs_c", "hgvs_p", "mutasyon_turu", "kodon_no", "insan_aa", "mutant_aa",
             "aa_korunum", "aa_korunum_bolgesel", "mutant_aa_baska_turde",
             "risk_skoru", "risk_skoru_B", "skor_kaynagi", "clinvar_sinifi"]].to_csv(
            os.path.join(SONUC_KLASORU, f"{gen}_risk_skorlari.csv"), index=False)
    print("\nKaydedildi: sonuclar/ (tablolar, grafikler, risk skorları), modeller/ (son modeller)")
