"""
ADIM 5 — Web uygulaması (Streamlit)
===================================

NE YAPAR?
    Ana modelin (Model A) risk skorlarını bir web sayfasında gösterir.
    Kullanıcı geni seçer ve ya bir mutasyon adı (ör. c.181T>G) ya da kendi DNA
    dizisini girer. Uygulama:
      - mutasyonları bulur,
      - her birinin risk skorunu ve biliniyorsa ClinVar sınıfını gösterir,
      - 6 türün o bölgedeki amino asitlerini yan yana gösterir,
      - gen boyunca korunumu grafikle gösterir.

NASIL ÇALIŞIR?
    Model her seferinde yeniden çalıştırılmaz. Adım 4'te gendeki olası bütün tek
    harf mutasyonlarının risk skoru önceden hesaplandı
    (sonuclar/<GEN>_risk_skorlari.csv). Uygulama bu tablodan okur.

STREAMLIT NEDİR?
    Python kodunu web sayfasına çeviren bir kütüphane. st.text_input() yazınca
    sayfada yazı kutusu, st.dataframe() yazınca tablo çıkar.

KULLANIM:
    streamlit run adim5_uygulama.py

GEREKSİNİMLER:
    streamlit, pandas (ve adım 2 ile 4'ün çıktıları)
"""
import os
import re

import altair as alt
import pandas as pd
import streamlit as st

# ---------------------------------------------------------------------------
# Ayarlar
# ---------------------------------------------------------------------------
KLASOR = os.path.dirname(os.path.abspath(__file__))
# Tablolar "sonuclar" klasöründe aranır. Klasör yoksa (ör. Hugging Face'e klasörsüz
# yüklendiğinde) uygulama dosyasının yanında aranır.
SONUC_KLASORU = os.path.join(KLASOR, "sonuclar")
if not os.path.isdir(SONUC_KLASORU):
    SONUC_KLASORU = KLASOR

GENLER = {
    "HBB": "HBB — hemoglobin beta (NM_000518.5, 147 amino asit)",
    "BRCA1": "BRCA1 (NM_007294.4, 1863 amino asit)",
}
# "Örnek dizi" düğmesinin diziye eklediği mutasyonlar: biri zararlı, biri zararsız
ORNEK_MUTASYONLAR = {
    "HBB": ["c.9T>C", "c.20A>T"],       # sessiz yaygın varyant, orak hücre (HbS)
    "BRCA1": ["c.181T>G", "c.2612C>T"],  # Cys61Gly (zararlı), Pro871Leu (zararsız)
}
TURLER = [("insan", "İnsan"), ("sempanze", "Şempanze"), ("fare", "Fare"),
          ("inek", "İnek"), ("domuz", "Domuz"), ("at", "At")]

TUR_ACIKLAMA = {
    "missense": "Amino asit değişimi (missense)",
    "nonsense": "Erken stop kodonu (nonsense)",
    "sinonim": "Sessiz değişim (sinonim): amino asit değişmiyor",
    "start_kaybi": "Başlangıç kodonu kaybı",
    "stop_kaybi": "Stop kodonu kaybı",
}
CLINVAR_TR = {
    "Pathogenic": "Zararlı",
    "Likely pathogenic": "Olası zararlı",
    "Pathogenic/Likely pathogenic": "Zararlı",
    "Benign": "Zararsız",
    "Likely benign": "Olası zararsız",
    "Benign/Likely benign": "Zararsız",
}
UC_HARF = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln",
           "E": "Glu", "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys",
           "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
           "Y": "Tyr", "V": "Val", "*": "Stop"}
KALIP = re.compile(r"^c\.(\d+)([ACGT])>([ACGT])$")  # ör. c.181T>G


# ---------------------------------------------------------------------------
# Veri okuma ve yardımcı fonksiyonlar
# ---------------------------------------------------------------------------
@st.cache_data  # tabloları bir kez oku, sonra hafızadan kullan
def verileri_oku(gen):
    risk = pd.read_csv(os.path.join(SONUC_KLASORU, f"{gen}_risk_skorlari.csv"))
    pozisyon = pd.read_csv(os.path.join(SONUC_KLASORU, f"{gen}_pozisyon_korunum.csv"))
    kodonlar = pozisyon.drop_duplicates("kodon_no").set_index("kodon_no")
    referans = "".join(pozisyon.sort_values("c_pos")["nt_insan"])  # insan CDS dizisi
    return risk.set_index("hgvs_c"), kodonlar, referans


def virgul(sayi, basamak=2):
    """0.97 -> '0,97' (Türkçe ondalık gösterimi)"""
    return f"{sayi:.{basamak}f}".replace(".", ",")


def risk_duzeyi(skor):
    if skor >= 0.7:
        return "Yüksek"
    if skor >= 0.3:
        return "Orta"
    return "Düşük"


def clinvar_kisa(sinif):
    return CLINVAR_TR.get(sinif, "Bilinmiyor") if isinstance(sinif, str) else "Bilinmiyor"


def mutasyon_adi_duzelt(ad):
    """' c.181t>g ' -> 'c.181T>G'"""
    ad = ad.strip().replace(" ", "")
    return "c." + ad[2:].upper() if ad[:2].lower() == "c." else ad


def mutasyon_adi_kontrol(ad, referans):
    """Mutasyon adı geçerli mi? Geçerliyse None, değilse hata mesajı döndürür."""
    eslesme = KALIP.match(ad)
    if not eslesme:
        return "Mutasyonu c.181T>G biçiminde yazın: c. + pozisyon + eski harf + > + yeni harf."
    pozisyon, eski, yeni = int(eslesme[1]), eslesme[2], eslesme[3]
    if not 1 <= pozisyon <= len(referans):
        return f"Pozisyon 1 ile {len(referans)} arasında olmalı."
    if referans[pozisyon - 1] != eski:
        return (f"İnsan dizisinde c.{pozisyon} pozisyonunda {referans[pozisyon - 1]} var, "
                f"{eski} değil. Örneğin c.{pozisyon}{referans[pozisyon - 1]}>... yazabilirsiniz.")
    if eski == yeni:
        return "Eski ve yeni harf aynı olamaz."
    return None


def dizi_temizle(metin):
    """FASTA başlığını, boşlukları, satır sonlarını ve sayıları siler; büyük harfe çevirir."""
    satirlar = [s for s in metin.splitlines() if not s.startswith(">")]
    return re.sub(r"[\s\d]", "", "".join(satirlar)).upper()


def dizideki_mutasyonlar(dizi, referans):
    """Kullanıcının dizisini insan dizisiyle harf harf karşılaştırır, farkları listeler."""
    return [f"c.{i + 1}{r}>{d}" for i, (r, d) in enumerate(zip(referans, dizi)) if r != d]


def ornek_dizi_yukle(gen, referans):
    """İnsan dizisine örnek mutasyonları ekleyip yazı kutusuna koyar."""
    dizi = list(referans)
    for ad in ORNEK_MUTASYONLAR[gen]:
        eslesme = KALIP.match(ad)
        dizi[int(eslesme[1]) - 1] = eslesme[3]
    dizi = "".join(dizi)
    satirlar = [dizi[i:i + 60] for i in range(0, len(dizi), 60)]
    st.session_state[f"dizi_{gen}"] = f">ornek_{gen}\n" + "\n".join(satirlar)


# ---------------------------------------------------------------------------
# Görseller
# ---------------------------------------------------------------------------
def tur_penceresi(kodonlar, kodon_no, genislik=5):
    """6 türün, mutasyonun ±5 amino asit çevresindeki amino asitlerini HTML tablo yapar."""
    bas = max(1, kodon_no - genislik)
    son = min(int(kodonlar.index.max()), kodon_no + genislik)
    pozisyonlar = range(bas, son + 1)
    hucre = "padding:3px 7px;text-align:center;font-family:monospace;"
    vurgu = "background:#e3eefb;font-weight:700;"

    html = "<table style='border-collapse:collapse;margin:4px 0 16px 0'><tr><td></td>"
    for k in pozisyonlar:
        html += (f"<td style='{hucre}font-size:11px;color:#666666;"
                 f"{vurgu if k == kodon_no else ''}'>{k}</td>")
    html += "</tr>"
    for kolon, ad in TURLER:
        html += f"<tr><td style='padding:3px 12px 3px 0;color:#191919'>{ad}</td>"
        for k in pozisyonlar:
            html += (f"<td style='{hucre}font-size:15px;"
                     f"{vurgu if k == kodon_no else ''}'>{kodonlar.at[k, 'aa_' + kolon]}</td>")
        html += "</tr>"
    return html + "</table>"


def korunum_grafigi(kodonlar, kodon_no):
    """Gen boyunca bölgesel korunum çizgisi; kesikli çizgi seçilen mutasyonun yeri."""
    veri = kodonlar.reset_index()[["kodon_no", "aa_korunum_bolgesel"]]
    cizgi = alt.Chart(veri).mark_line(color="#257de0", strokeWidth=2).encode(
        x=alt.X("kodon_no:Q", title="Amino asit pozisyonu", axis=alt.Axis(format="d"),
                scale=alt.Scale(domain=[1, int(veri["kodon_no"].max())], nice=False)),
        y=alt.Y("aa_korunum_bolgesel:Q", title="Bölgesel korunum",
                scale=alt.Scale(domain=[0, 1])),
        tooltip=[alt.Tooltip("kodon_no:Q", title="Pozisyon"),
                 alt.Tooltip("aa_korunum_bolgesel:Q", title="Bölgesel korunum", format=".2f")],
    )
    isaret = alt.Chart(pd.DataFrame({"kodon_no": [kodon_no]})).mark_rule(
        color="#191919", strokeDash=[4, 3], strokeWidth=1.5).encode(x="kodon_no:Q")
    return (cizgi + isaret).properties(height=220)


def mutasyon_ayrintisi(hgvs_c, satir, kodonlar):
    """Seçilen mutasyonun risk skorunu, açıklamasını ve türler arası karşılaştırmasını gösterir."""
    st.subheader(f"{hgvs_c}  ·  {satir.hgvs_p}")
    st.caption(TUR_ACIKLAMA[satir.mutasyon_turu])

    sol, orta, sag = st.columns(3)
    sol.metric("Risk skoru (0–1)", virgul(satir.risk_skoru))
    orta.metric("Risk düzeyi", risk_duzeyi(satir.risk_skoru))
    sag.metric("ClinVar sınıfı", clinvar_kisa(satir.clinvar_sinifi),
               help=satir.clinvar_sinifi if isinstance(satir.clinvar_sinifi, str)
               else "ClinVar'da kayıtlı değil ya da anlamı belirsiz (VUS)")

    # Skorun neden böyle çıktığını anlatan cümleler
    insan, mutant = UC_HARF[satir.insan_aa], UC_HARF[satir.mutant_aa]
    ayni_tur_sayisi = round(satir.aa_korunum * 5)
    cumleler = [f"Diğer 5 türün **{ayni_tur_sayisi}** tanesinde bu pozisyonda insanla aynı "
                f"amino asit ({insan}) var. Korunum skoru: {virgul(satir.aa_korunum)}."]
    if satir.mutasyon_turu in ("missense", "start_kaybi"):
        if satir.mutant_aa_baska_turde:
            cumleler.append(f"Mutant amino asit ({mutant}) başka bir türde bu pozisyonda doğal "
                            f"olarak bulunuyor. Bu, değişimin zararsız olabileceğine işaret eder.")
        else:
            cumleler.append(f"Mutant amino asit ({mutant}) diğer türlerin hiçbirinde bu "
                            f"pozisyonda bulunmuyor.")
    elif satir.mutasyon_turu == "nonsense":
        cumleler.append(f"Protein {satir.kodon_no - 1}. amino asitten sonra erken biter.")
    cumleler.append(f"Çevresindeki ±5 amino asidin ortalama korunumu: "
                    f"{virgul(satir.aa_korunum_bolgesel)}.")
    if satir.skor_kaynagi == "capraz dogrulama":
        cumleler.append("Bu mutasyon ClinVar'da kayıtlı. Gösterilen skor, bu mutasyonu "
                        "eğitimde hiç görmemiş bir modelden (çapraz doğrulama) geliyor.")
    st.markdown("\n".join(f"- {c}" for c in cumleler))

    st.markdown("**6 türde bu bölgedeki amino asitler** (vurgulu sütun: mutasyonun yeri)")
    st.markdown(tur_penceresi(kodonlar, int(satir.kodon_no)), unsafe_allow_html=True)

    st.markdown("**Gen boyunca bölgesel korunum** (kesikli çizgi: mutasyonun yeri)")
    st.altair_chart(korunum_grafigi(kodonlar, int(satir.kodon_no)), width="stretch")


# ---------------------------------------------------------------------------
# Sayfa
# ---------------------------------------------------------------------------
st.set_page_config(page_title="Evrimsel Korunum ile Mutasyon Risk Analizi", layout="centered")
st.title("Evrimsel Korunum ile Mutasyon Risk Analizi")
st.write("HBB ve BRCA1 genlerindeki tek nükleotid değişimlerinin zararlı olma olasılığını "
         "tahmin eder. Tahmin, 6 memeli türündeki evrimsel korunuma dayanan bir Random "
         "Forest modeliyle (Model A) yapılır.")

gen = st.radio("Gen", list(GENLER), format_func=lambda g: GENLER[g], horizontal=True)
risk, kodonlar, referans = verileri_oku(gen)
giris = st.radio("Giriş türü", ["Mutasyon adı", "DNA dizisi"], horizontal=True)

# --- 1) Girişten mutasyon listesini çıkar ---
if giris == "Mutasyon adı":
    ad = st.text_input("Mutasyon (c. gösterimi)", value=ORNEK_MUTASYONLAR[gen][-1],
                       key=f"ad_{gen}",
                       help="Örnek: c.181T>G, kodlayan dizinin 181. harfinin T'den G'ye değişmesi")
    ad = mutasyon_adi_duzelt(ad)
    hata = mutasyon_adi_kontrol(ad, referans)
    if hata:
        st.error(hata)
        st.stop()
    mutasyonlar = [ad]
else:
    st.button("Örnek dizi yükle", on_click=ornek_dizi_yukle, args=(gen, referans),
              help="İnsan dizisine biri zararlı, biri zararsız iki mutasyon ekler")
    metin = st.text_area("Kodlayan DNA dizisi (CDS)", key=f"dizi_{gen}", height=160,
                         placeholder="ATG ile başlayıp stop kodonuyla biten dizi. "
                                     "FASTA başlığı (>...) olabilir.")
    if not metin.strip():
        st.info(f"Dizi yapıştırın ya da örnek diziyi yükleyin. İnsan {gen} kodlayan dizisi "
                f"{len(referans)} nükleotid uzunluğunda.")
        st.stop()
    dizi = dizi_temizle(metin)
    yabanci = sorted(set(dizi) - set("ACGT"))
    if yabanci:
        st.error(f"Dizide A, C, G, T dışında harf var: {', '.join(yabanci)}")
        st.stop()
    if len(dizi) != len(referans):
        st.error(f"Dizi {len(dizi)} nükleotid, insan {gen} kodlayan dizisi ise {len(referans)} "
                 f"nükleotid. Bu araç sadece tek harf değişimlerini değerlendiriyor; ekleme ya "
                 f"da silme içeren diziler ve UTR bölgeleri kapsam dışında.")
        st.stop()
    mutasyonlar = dizideki_mutasyonlar(dizi, referans)
    if not mutasyonlar:
        st.success("Dizi insan referans dizisiyle aynı, mutasyon bulunamadı.")
        st.stop()
    if len(mutasyonlar) > 50:
        st.warning(f"{len(mutasyonlar)} fark bulundu. Bu kadar çok fark, dizinin başka bir "
                   f"türe ya da başka bir gene ait olduğunu gösterebilir.")

# --- 2) Sonuçlar ---
secilenler = risk.loc[mutasyonlar]
if len(mutasyonlar) > 1:
    st.markdown(f"**{len(mutasyonlar)} mutasyon bulundu**")
    ozet = pd.DataFrame({
        "Mutasyon": secilenler.index,
        "Protein": secilenler["hgvs_p"].values,
        "Tür": secilenler["mutasyon_turu"].values,
        "Risk skoru": secilenler["risk_skoru"].round(2).values,
        "Risk düzeyi": [risk_duzeyi(s) for s in secilenler["risk_skoru"]],
        "ClinVar": [clinvar_kisa(s) for s in secilenler["clinvar_sinifi"]],
    })
    st.dataframe(ozet, hide_index=True)
    secim = st.selectbox("Ayrıntısını görmek istediğin mutasyon", mutasyonlar)
else:
    secim = mutasyonlar[0]

st.divider()
mutasyon_ayrintisi(secim, risk.loc[secim], kodonlar)

with st.expander("Risk skoru nasıl hesaplanıyor?"):
    st.markdown(
        "- İnsan, şempanze, fare, inek, domuz ve at dizileri kodon düzeyinde hizalandı.\n"
        "- Her pozisyon için diğer 5 türün kaçında insanla aynı amino asidin olduğu "
        "(korunum) ve mutant amino asidin başka bir türde bulunup bulunmadığı hesaplandı.\n"
        "- Random Forest modeli, ClinVar'da zararlı ya da zararsız olduğu bilinen 3.143 "
        "mutasyonla eğitildi.\n"
        "- Skor 0 ile 1 arasında: 0,7 ve üstü yüksek, 0,3–0,7 orta, 0,3'ün altı düşük risk.\n"
        "- Missense mutasyonlarda, model eğitimde görmediği mutasyonlarda AUC 0,87 başarı "
        "gösterdi (çapraz doğrulama).")

st.divider()
st.caption("Bu araç bir TÜBİTAK araştırma projesi kapsamında geliştirildi. Sonuçlar araştırma "
           "amaçlıdır; tıbbi tanı ya da tedavi kararı için kullanılamaz.")
