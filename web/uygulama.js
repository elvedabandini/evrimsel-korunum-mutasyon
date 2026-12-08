/*
  ADIM 5 (web sürümü) — uygulama.js
  =================================

  NE YAPAR?
      Web sitesinin çalışma mantığı. adim5_uygulama.py'deki Streamlit
      uygulamasının tarayıcıda çalışan hâli; Vercel'deki site bu dosyayla çalışır.
      Kullanıcı geni seçer ve ya bir mutasyon adı (ör. c.181T>G) ya da kendi DNA
      dizisini girer. Sayfa:
        - mutasyonları bulur,
        - her birinin risk skorunu ve biliniyorsa ClinVar sınıfını gösterir,
        - 6 türün o bölgedeki amino asitlerini yan yana gösterir,
        - gen boyunca korunumu grafikle gösterir.

  NASIL ÇALIŞIR?
      Model tarayıcıda çalışmaz. Adım 4'te gendeki olası bütün tek harf
      mutasyonlarının risk skoru önceden hesaplandı
      (sonuclar/<GEN>_risk_skorlari.csv). Bu dosya o tabloyu ve korunum tablosunu
      (sonuclar/<GEN>_pozisyon_korunum.csv) okur, girilen mutasyonu tabloda bulur.

  PYTHON SÜRÜMÜYLE İLİŞKİSİ
      Fonksiyonlar adim5_uygulama.py'dekilerle aynı işi yapar ve aynı adları
      taşır (ör. risk_duzeyi -> riskDuzeyi, tur_penceresi -> turPenceresi).
*/
"use strict";

// ---------------------------------------------------------------------------
// Ayarlar (adim5_uygulama.py ile aynı)
// ---------------------------------------------------------------------------
// "Örnek dizi" düğmesinin diziye eklediği mutasyonlar: biri zararlı, biri zararsız
const ORNEK_MUTASYONLAR = {
  HBB: ["c.9T>C", "c.20A>T"],        // sessiz yaygın varyant, orak hücre (HbS)
  BRCA1: ["c.181T>G", "c.2612C>T"],  // Cys61Gly (zararlı), Pro871Leu (zararsız)
};
const TURLER = [["insan", "İnsan"], ["sempanze", "Şempanze"], ["fare", "Fare"],
                ["inek", "İnek"], ["domuz", "Domuz"], ["at", "At"]];
const GEN_NOTU = {  // gen düğmelerinin altındaki açıklama
  HBB: "Hemoglobin beta geni (NM_000518.5), 147 amino asit",
  BRCA1: "BRCA1 geni (NM_007294.4), 1863 amino asit",
};

const TUR_ACIKLAMA = {
  missense: "Amino asit değişimi (missense)",
  nonsense: "Erken stop kodonu (nonsense)",
  sinonim: "Sessiz değişim (sinonim): amino asit değişmiyor",
  start_kaybi: "Başlangıç kodonu kaybı",
  stop_kaybi: "Stop kodonu kaybı",
};
const CLINVAR_TR = {
  "Pathogenic": "Zararlı",
  "Likely pathogenic": "Olası zararlı",
  "Pathogenic/Likely pathogenic": "Zararlı",
  "Benign": "Zararsız",
  "Likely benign": "Olası zararsız",
  "Benign/Likely benign": "Zararsız",
};
const UC_HARF = {
  A: "Ala", R: "Arg", N: "Asn", D: "Asp", C: "Cys", Q: "Gln", E: "Glu", G: "Gly",
  H: "His", I: "Ile", L: "Leu", K: "Lys", M: "Met", F: "Phe", P: "Pro", S: "Ser",
  T: "Thr", W: "Trp", Y: "Tyr", V: "Val", "*": "Stop",
};
const KALIP = /^c\.(\d+)([ACGT])>([ACGT])$/;  // ör. c.181T>G

// Sayfanın o anki durumu: seçili gen, giriş türü ve her gen için yazılanlar
const durum = {
  gen: "HBB",
  giris: "ad",  // "ad" = mutasyon adı, "dizi" = DNA dizisi
  girdiler: {
    HBB: { ad: ORNEK_MUTASYONLAR.HBB[1], dizi: "" },
    BRCA1: { ad: ORNEK_MUTASYONLAR.BRCA1[1], dizi: "" },
  },
};
const veriler = {};    // okunan tablolar; her gen yalnızca bir kez indirilir
let istekNo = 0;       // üst üste tıklamalarda yalnızca son isteğin sonucu gösterilir
let sonGrafik = null;  // pencere boyutu değişince grafiği yeniden çizmek için

const eleman = (kimlik) => document.getElementById(kimlik);


// ---------------------------------------------------------------------------
// Veri okuma ve yardımcı fonksiyonlar
// ---------------------------------------------------------------------------
async function csvOku(yol) {
  /* CSV dosyasını indirip her satırı {sütun adı: değer} nesnesine çevirir.
     Tablolarımızdaki hiçbir değerde virgül olmadığı için satırları virgülden
     bölmek yeterli. */
  const yanit = await fetch(yol);
  if (!yanit.ok) throw new Error(`${yol} okunamadı (${yanit.status})`);
  const satirlar = (await yanit.text()).trim().split(/\r?\n/);
  const basliklar = satirlar[0].split(",");
  return satirlar.slice(1).map((satir) => {
    const degerler = satir.split(",");
    const kayit = {};
    basliklar.forEach((baslik, i) => { kayit[baslik] = degerler[i] ?? ""; });
    return kayit;
  });
}

async function tablolariHazirla(gen) {
  const [riskSatirlari, pozisyonSatirlari] = await Promise.all([
    csvOku(`sonuclar/${gen}_risk_skorlari.csv`),
    csvOku(`sonuclar/${gen}_pozisyon_korunum.csv`),
  ]);

  // Risk tablosu: mutasyon adından (ör. c.181T>G) o mutasyonun satırına
  const risk = new Map();
  for (const s of riskSatirlari) {
    risk.set(s.hgvs_c, {
      hgvs_p: s.hgvs_p,
      mutasyon_turu: s.mutasyon_turu,
      kodon_no: Number(s.kodon_no),
      insan_aa: s.insan_aa,
      mutant_aa: s.mutant_aa,
      aa_korunum: Number(s.aa_korunum),
      aa_korunum_bolgesel: Number(s.aa_korunum_bolgesel),
      mutant_aa_baska_turde: s.mutant_aa_baska_turde === "1",
      risk_skoru: Number(s.risk_skoru),       // Model A'nın skoru
      skor_kaynagi: s.skor_kaynagi,
      clinvar_sinifi: s.clinvar_sinifi,       // boşsa ClinVar'da yok
    });
  }

  // İnsan kodlayan dizisi (CDS): korunum tablosundaki insan harfleri sırayla
  pozisyonSatirlari.sort((a, b) => Number(a.c_pos) - Number(b.c_pos));
  const referans = pozisyonSatirlari.map((s) => s.nt_insan).join("");

  // Kodon tablosu: her kodonun (amino asidin) ilk satırı
  const kodonlar = new Map();
  for (const s of pozisyonSatirlari) {
    const no = Number(s.kodon_no);
    if (!kodonlar.has(no)) kodonlar.set(no, s);
  }
  const bolgesel = [...kodonlar].map(([no, s]) => [no, Number(s.aa_korunum_bolgesel)]);
  const sonKodon = bolgesel[bolgesel.length - 1][0];

  return { risk, kodonlar, referans, bolgesel, sonKodon };
}

function verileriOku(gen) {
  /* Tabloları ilk istendiğinde indirir, sonra hafızadan verir. */
  if (!veriler[gen]) {
    veriler[gen] = tablolariHazirla(gen).catch((hata) => {
      delete veriler[gen];  // indirme başarısız olduysa bir sonraki denemede tekrar dene
      throw hata;
    });
  }
  return veriler[gen];
}

function virgul(sayi, basamak = 2) {
  /* 0.97 -> "0,97" (Türkçe ondalık gösterimi) */
  return Number(sayi).toFixed(basamak).replace(".", ",");
}

function riskDuzeyi(skor) {
  if (skor >= 0.7) return "Yüksek";
  if (skor >= 0.3) return "Orta";
  return "Düşük";
}

function clinvarKisa(sinif) {
  return CLINVAR_TR[sinif] || "Bilinmiyor";
}

function duzeySinifi(skor) {
  /* Risk düzeyinin renk sınıfı (renkleri stil.css'te): "yuksek", "orta" ya da "dusuk" */
  if (skor >= 0.7) return "yuksek";
  if (skor >= 0.3) return "orta";
  return "dusuk";
}

function duzeyEtiketi(skor, ek = "") {
  /* Renkli noktalı küçük etiket, ör. "Orta risk" */
  return `<span class="duzey ${duzeySinifi(skor)}">${riskDuzeyi(skor)}${ek}</span>`;
}

function kacir(metin) {
  /* Yazıyı HTML'e güvenle koymak için < > & " ' işaretlerini kodlar. */
  const karsilik = { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" };
  return String(metin).replace(/[&<>"']/g, (h) => karsilik[h]);
}

function mutasyonAdiDuzelt(ad) {
  /* " c.181t>g " -> "c.181T>G" */
  ad = ad.trim().replace(/\s/g, "");
  return ad.slice(0, 2).toLowerCase() === "c." ? "c." + ad.slice(2).toUpperCase() : ad;
}

function mutasyonAdiKontrol(ad, referans) {
  /* Mutasyon adı geçerli mi? Geçerliyse null, değilse hata mesajı döndürür. */
  const eslesme = ad.match(KALIP);
  if (!eslesme) {
    return "Mutasyonu c.181T>G biçiminde yazın: c. + pozisyon + eski harf + > + yeni harf.";
  }
  const pozisyon = Number(eslesme[1]);
  const eski = eslesme[2];
  const yeni = eslesme[3];
  if (pozisyon < 1 || pozisyon > referans.length) {
    return `Pozisyon 1 ile ${referans.length} arasında olmalı.`;
  }
  if (referans[pozisyon - 1] !== eski) {
    return `İnsan dizisinde c.${pozisyon} pozisyonunda ${referans[pozisyon - 1]} var, ` +
           `${eski} değil. Örneğin c.${pozisyon}${referans[pozisyon - 1]}>... yazabilirsiniz.`;
  }
  if (eski === yeni) return "Eski ve yeni harf aynı olamaz.";
  return null;
}

function diziTemizle(metin) {
  /* FASTA başlığını, boşlukları, satır sonlarını ve sayıları siler; büyük harfe çevirir. */
  const satirlar = metin.split(/\r?\n/).filter((s) => !s.startsWith(">"));
  return satirlar.join("").replace(/[\s\d]/g, "").toUpperCase();
}

function dizidekiMutasyonlar(dizi, referans) {
  /* Kullanıcının dizisini insan dizisiyle harf harf karşılaştırır, farkları listeler. */
  const farklar = [];
  for (let i = 0; i < referans.length; i++) {
    if (referans[i] !== dizi[i]) farklar.push(`c.${i + 1}${referans[i]}>${dizi[i]}`);
  }
  return farklar;
}

function ornekDiziYukle(gen, referans) {
  /* İnsan dizisine örnek mutasyonları ekler, 60 harflik satırlarla FASTA yapar. */
  const dizi = referans.split("");
  for (const ad of ORNEK_MUTASYONLAR[gen]) {
    const eslesme = ad.match(KALIP);
    dizi[Number(eslesme[1]) - 1] = eslesme[3];
  }
  const birlesik = dizi.join("");
  const satirlar = [];
  for (let i = 0; i < birlesik.length; i += 60) satirlar.push(birlesik.slice(i, i + 60));
  return `>ornek_${gen}\n` + satirlar.join("\n");
}


// ---------------------------------------------------------------------------
// Görseller
// ---------------------------------------------------------------------------
function turPenceresi(veri, kodonNo, genislik = 5) {
  /* 6 türün, mutasyonun ±5 amino asit çevresindeki amino asitlerini HTML tablo yapar. */
  const bas = Math.max(1, kodonNo - genislik);
  const son = Math.min(veri.sonKodon, kodonNo + genislik);
  const pozisyonlar = [];
  for (let k = bas; k <= son; k++) pozisyonlar.push(k);
  const vurgu = (k) => (k === kodonNo ? ' class="vurgu"' : "");

  let html = '<table class="tur-tablosu"><thead><tr><th scope="col"></th>';
  html += pozisyonlar.map((k) => `<th scope="col"${vurgu(k)}>${k}</th>`).join("");
  html += "</tr></thead><tbody>";
  for (const [kolon, ad] of TURLER) {
    html += `<tr><th scope="row">${ad}</th>`;
    html += pozisyonlar.map((k) => `<td${vurgu(k)}>${veri.kodonlar.get(k)["aa_" + kolon]}</td>`).join("");
    html += "</tr>";
  }
  return html + "</tbody></table>";
}

function eksenIsaretleri(enBuyuk, hedefSayi) {
  /* Yatay eksen için yuvarlak sayılar seçer (10, 20, 50, 100, 200, 500 ... adımlarla). */
  const kaba = enBuyuk / hedefSayi;
  let adim = Math.pow(10, Math.floor(Math.log10(kaba)));
  const oran = kaba / adim;
  if (oran >= 7.07) adim *= 10;
  else if (oran >= 3.16) adim *= 5;
  else if (oran >= 1.41) adim *= 2;
  const isaretler = [];
  for (let k = adim; k <= enBuyuk; k += adim) isaretler.push(k);
  return isaretler;
}

function korunumGrafigi(kutu, veri, kodonNo) {
  /* Gen boyunca bölgesel korunum çizgisi; kesikli çizgi seçilen mutasyonun yeri. */
  const genislik = Math.max(Math.floor(kutu.clientWidth), 280);
  const yukseklik = 260;
  const kenar = { ust: 14, sag: 16, alt: 46, sol: 58 };
  const cizimG = genislik - kenar.sol - kenar.sag;   // çizim alanının genişliği
  const cizimY = yukseklik - kenar.ust - kenar.alt;  // çizim alanının yüksekliği
  const altKenar = kenar.ust + cizimY;
  const xKonum = (k) => kenar.sol + ((k - 1) / (veri.sonKodon - 1)) * cizimG;
  const yKonum = (d) => kenar.ust + (1 - d) * cizimY;  // korunum 0–1 arası
  const secilenKorunum = Number(veri.kodonlar.get(kodonNo).aa_korunum_bolgesel);
  const aciklama = `Gen boyunca bölgesel korunum grafiği. Kesikli çizgi mutasyonun yeri: ` +
                   `${kodonNo}. amino asit, bölgesel korunum ${virgul(secilenKorunum)}.`;

  let svg = `<svg width="${genislik}" height="${yukseklik}" role="img" aria-label="${kacir(aciklama)}">`;
  // Yatay ızgara çizgileri ve dikey eksen yazıları (0,0 ... 1,0)
  for (let i = 0; i <= 5; i++) {
    const d = i / 5;
    const y = yKonum(d).toFixed(1);
    svg += `<line class="izgara" x1="${kenar.sol}" x2="${kenar.sol + cizimG}" y1="${y}" y2="${y}"/>`;
    svg += `<text class="eksen-yazi" x="${kenar.sol - 8}" y="${y}" dy="0.32em" text-anchor="end">${virgul(d, 1)}</text>`;
  }
  // Yatay eksen çizgisi ve pozisyon sayıları
  svg += `<line class="eksen-cizgi" x1="${kenar.sol}" x2="${kenar.sol + cizimG}" y1="${altKenar}" y2="${altKenar}"/>`;
  for (const k of eksenIsaretleri(veri.sonKodon, Math.max(3, Math.floor(cizimG / 80)))) {
    const x = xKonum(k).toFixed(1);
    svg += `<line class="eksen-cizgi" x1="${x}" x2="${x}" y1="${altKenar}" y2="${altKenar + 5}"/>`;
    svg += `<text class="eksen-yazi" x="${x}" y="${altKenar + 18}" text-anchor="middle">${k}</text>`;
  }
  // Eksen başlıkları
  svg += `<text class="eksen-baslik" x="${kenar.sol + cizimG / 2}" y="${yukseklik - 6}" text-anchor="middle">Amino asit pozisyonu</text>`;
  svg += `<text class="eksen-baslik" transform="translate(14 ${kenar.ust + cizimY / 2}) rotate(-90)" text-anchor="middle">Bölgesel korunum</text>`;
  // Korunum çizgisi
  const noktalar = veri.bolgesel.map(([k, d]) => `${xKonum(k).toFixed(1)},${yKonum(d).toFixed(1)}`).join(" ");
  svg += `<polyline class="korunum-cizgisi" points="${noktalar}"/>`;
  // Mutasyonun yeri (kesikli çizgi)
  const mx = xKonum(kodonNo).toFixed(1);
  svg += `<line class="mutasyon-isareti" x1="${mx}" x2="${mx}" y1="${kenar.ust}" y2="${altKenar}"/>`;
  // Fareyle gezinme için: dikey çizgi, nokta ve fareyi algılayan görünmez alan
  svg += `<line class="gezinme-cizgisi" y1="${kenar.ust}" y2="${altKenar}" visibility="hidden"/>`;
  svg += `<circle class="gezinme-noktasi" r="4" visibility="hidden"/>`;
  svg += `<rect class="gezinme-alani" x="${kenar.sol}" y="${kenar.ust}" width="${cizimG}" height="${cizimY}"/>`;
  svg += "</svg>";
  kutu.innerHTML = svg + '<div class="grafik-ipucu" hidden></div>';

  // Fare grafiğin üzerindeyken en yakın pozisyonun değerini göster
  const svgEl = kutu.querySelector("svg");
  const alan = kutu.querySelector(".gezinme-alani");
  const dikey = kutu.querySelector(".gezinme-cizgisi");
  const nokta = kutu.querySelector(".gezinme-noktasi");
  const ipucu = kutu.querySelector(".grafik-ipucu");
  const degeriGoster = (olay) => {
    const fareX = olay.clientX - svgEl.getBoundingClientRect().left;
    const oran = (fareX - kenar.sol) / cizimG;
    const k = Math.min(veri.sonKodon, Math.max(1, Math.round(1 + oran * (veri.sonKodon - 1))));
    const d = Number(veri.kodonlar.get(k).aa_korunum_bolgesel);
    const x = xKonum(k);
    const y = yKonum(d);
    dikey.setAttribute("x1", x);
    dikey.setAttribute("x2", x);
    dikey.setAttribute("visibility", "visible");
    nokta.setAttribute("cx", x);
    nokta.setAttribute("cy", y);
    nokta.setAttribute("visibility", "visible");
    ipucu.innerHTML = `Pozisyon <strong>${k}</strong><br>Bölgesel korunum <strong>${virgul(d)}</strong>`;
    ipucu.hidden = false;
    const ipucuG = ipucu.offsetWidth;
    ipucu.style.left = `${x + 12 + ipucuG > genislik ? x - 12 - ipucuG : x + 12}px`;
    ipucu.style.top = `${Math.max(0, y - 52)}px`;
  };
  alan.addEventListener("pointermove", degeriGoster);
  alan.addEventListener("pointerdown", degeriGoster);  // telefonda dokununca da göster
  alan.addEventListener("pointerleave", () => {
    dikey.setAttribute("visibility", "hidden");
    nokta.setAttribute("visibility", "hidden");
    ipucu.hidden = true;
  });
}

function mutasyonAyrintisi(hgvsC, veri) {
  /* Seçilen mutasyonun risk skorunu, açıklamasını ve türler arası karşılaştırmasını gösterir. */
  const satir = veri.risk.get(hgvsC);
  const insan = UC_HARF[satir.insan_aa];
  const mutant = UC_HARF[satir.mutant_aa];

  // Skorun neden böyle çıktığını anlatan cümleler
  const ayniTurSayisi = Math.round(satir.aa_korunum * 5);
  const cumleler = [`Diğer 5 türün <strong>${ayniTurSayisi}</strong> tanesinde bu pozisyonda ` +
                    `insanla aynı amino asit (${insan}) var. Korunum skoru: ${virgul(satir.aa_korunum)}.`];
  if (satir.mutasyon_turu === "missense" || satir.mutasyon_turu === "start_kaybi") {
    if (satir.mutant_aa_baska_turde) {
      cumleler.push(`Mutant amino asit (${mutant}) başka bir türde bu pozisyonda doğal olarak ` +
                    `bulunuyor. Bu, değişimin zararsız olabileceğine işaret eder.`);
    } else {
      cumleler.push(`Mutant amino asit (${mutant}) diğer türlerin hiçbirinde bu pozisyonda bulunmuyor.`);
    }
  } else if (satir.mutasyon_turu === "nonsense") {
    cumleler.push(`Protein ${satir.kodon_no - 1}. amino asitten sonra erken biter.`);
  }
  cumleler.push(`Çevresindeki ±5 amino asidin ortalama korunumu: ${virgul(satir.aa_korunum_bolgesel)}.`);
  if (satir.skor_kaynagi === "capraz dogrulama") {
    cumleler.push("Bu mutasyon ClinVar'da kayıtlı. Gösterilen skor, bu mutasyonu eğitimde hiç " +
                  "görmemiş bir modelden (çapraz doğrulama) geliyor.");
  }
  const clinvarNotu = satir.clinvar_sinifi || "ClinVar'da kayıtlı değil ya da anlamı belirsiz (VUS)";
  const yuzde = Math.round(satir.risk_skoru * 100);  // çubuğun dolu kısmı

  eleman("ayrinti").innerHTML = `
    <div class="sonuc-baslik">
      <h2>${kacir(hgvsC)} <span class="protein">${kacir(satir.hgvs_p)}</span></h2>
      <p>${TUR_ACIKLAMA[satir.mutasyon_turu]}</p>
    </div>
    <div class="ozet-kutulari">
      <section class="kart">
        <h3 class="kucuk-baslik">Risk skoru (Model A)</h3>
        <div class="risk-satiri">
          <span class="deger">${virgul(satir.risk_skoru)}</span>
          ${duzeyEtiketi(satir.risk_skoru, " risk")}
        </div>
        <div class="olcer ${duzeySinifi(satir.risk_skoru)}" role="img"
             aria-label="0 ile 1 arasındaki ölçekte ${virgul(satir.risk_skoru)}"><span style="width:${yuzde}%"></span></div>
        <div class="olcek" aria-hidden="true"><span style="left:0">0</span><span style="left:30%">0,3</span><span style="left:70%">0,7</span><span style="left:100%">1</span></div>
      </section>
      <section class="kart">
        <h3 class="kucuk-baslik">ClinVar sınıfı</h3>
        <p class="clinvar-degeri">${clinvarKisa(satir.clinvar_sinifi)}</p>
        <p class="kart-notu">${kacir(clinvarNotu)}</p>
      </section>
    </div>
    <section class="kart">
      <h3>Skor neden böyle?</h3>
      <ul class="cumleler">${cumleler.map((c) => `<li>${c}</li>`).join("")}</ul>
    </section>
    <section class="kart">
      <h3>6 türde bu bölgedeki amino asitler</h3>
      <p class="kart-notu">Vurgulu sütun mutasyonun yeri.</p>
      <div class="kaydirma">${turPenceresi(veri, satir.kodon_no)}</div>
    </section>
    <section class="kart">
      <h3>Gen boyunca bölgesel korunum</h3>
      <p class="kart-notu">Kesikli çizgi mutasyonun yeri. Çizginin üzerine gelince ya da dokununca değer görünür.</p>
      <figure class="grafik" id="grafik"></figure>
    </section>`;

  sonGrafik = { veri, kodonNo: satir.kodon_no };
  korunumGrafigi(eleman("grafik"), veri, satir.kodon_no);
}


// ---------------------------------------------------------------------------
// Sayfa
// ---------------------------------------------------------------------------
function mesajGoster(tur, metin) {
  /* tur: "hata", "bilgi", "basari" ya da "uyari" */
  const kutu = eleman("mesaj");
  kutu.className = `mesaj ${tur}`;
  kutu.textContent = metin;
  kutu.hidden = false;
}

function mesajiGizle() {
  eleman("mesaj").hidden = true;
}

function mutasyonListesi(veri) {
  /* 1) Girişten mutasyon listesini çıkarır. Sorun varsa mesaj gösterip null döndürür. */
  const gen = durum.gen;
  if (durum.giris === "ad") {
    const ad = mutasyonAdiDuzelt(eleman("mutasyon-adi").value);
    const hata = mutasyonAdiKontrol(ad, veri.referans);
    if (hata) {
      mesajGoster("hata", hata);
      return null;
    }
    const [, pozisyon, eski, yeni] = ad.match(KALIP);
    return [`c.${Number(pozisyon)}${eski}>${yeni}`];  // "c.0181T>G" gibi yazımları düzeltir
  }

  const metin = eleman("dizi").value;
  if (!metin.trim()) {
    mesajGoster("bilgi", `Dizi yapıştırın ya da örnek diziyi yükleyin. İnsan ${gen} kodlayan ` +
                         `dizisi ${veri.referans.length} nükleotid uzunluğunda.`);
    return null;
  }
  const dizi = diziTemizle(metin);
  const yabanci = [...new Set(dizi.replace(/[ACGT]/g, ""))].sort();
  if (yabanci.length) {
    mesajGoster("hata", `Dizide A, C, G, T dışında harf var: ${yabanci.join(", ")}`);
    return null;
  }
  if (dizi.length !== veri.referans.length) {
    mesajGoster("hata", `Dizi ${dizi.length} nükleotid, insan ${gen} kodlayan dizisi ise ` +
                        `${veri.referans.length} nükleotid. Bu araç sadece tek harf değişimlerini ` +
                        `değerlendiriyor; ekleme ya da silme içeren diziler ve UTR bölgeleri kapsam dışında.`);
    return null;
  }
  const mutasyonlar = dizidekiMutasyonlar(dizi, veri.referans);
  if (!mutasyonlar.length) {
    mesajGoster("basari", "Dizi insan referans dizisiyle aynı, mutasyon bulunamadı.");
    return null;
  }
  if (mutasyonlar.length > 50) {
    mesajGoster("uyari", `${mutasyonlar.length} fark bulundu. Bu kadar çok fark, dizinin başka ` +
                         `bir türe ya da başka bir gene ait olduğunu gösterebilir.`);
  }
  return mutasyonlar;
}

function sonuclariGoster(mutasyonlar, veri) {
  /* 2) Sonuçlar: birden fazla mutasyon varsa özet tablo, sonra seçilenin ayrıntısı. */
  let html = "";
  if (mutasyonlar.length > 1) {
    html += `<section class="kart ozet-karti"><h3>${mutasyonlar.length} mutasyon bulundu</h3>` +
            '<p class="kart-notu">Ayrıntısını görmek istediğin mutasyona dokun.</p>' +
            '<div class="kaydirma"><table class="ozet-tablosu"><thead><tr><th>Mutasyon</th>' +
            '<th>Protein</th><th>Tür</th><th class="sayi">Risk skoru</th><th>Risk düzeyi</th>' +
            "<th>ClinVar</th></tr></thead><tbody>";
    for (const ad of mutasyonlar) {
      const s = veri.risk.get(ad);
      html += `<tr data-mutasyon="${kacir(ad)}">` +
              `<td><button type="button" class="satir-dugmesi">${kacir(ad)}</button></td>` +
              `<td>${kacir(s.hgvs_p)}</td><td>${s.mutasyon_turu}</td>` +
              `<td class="sayi">${virgul(s.risk_skoru)}</td><td>${duzeyEtiketi(s.risk_skoru)}</td>` +
              `<td>${clinvarKisa(s.clinvar_sinifi)}</td></tr>`;
    }
    html += "</tbody></table></div></section>";
  }
  html += '<div id="ayrinti"></div>';
  eleman("sonuc").innerHTML = html;

  // Tablodaki bir satıra dokununca o mutasyonun ayrıntısını göster ve oraya kaydır
  const satirlar = eleman("sonuc").querySelectorAll("tr[data-mutasyon]");
  const yumusak = window.matchMedia("(prefers-reduced-motion: reduce)").matches ? "auto" : "smooth";
  for (const satir of satirlar) {
    satir.addEventListener("click", () => {
      satirlar.forEach((s) => s.classList.toggle("secili", s === satir));
      mutasyonAyrintisi(satir.dataset.mutasyon, veri);
      eleman("ayrinti").scrollIntoView({ behavior: yumusak, block: "start" });
    });
  }
  if (satirlar.length) satirlar[0].classList.add("secili");
  mutasyonAyrintisi(mutasyonlar[0], veri);
}

async function ekraniGuncelle() {
  /* Seçimlere göre sayfayı baştan çizer. Her değişiklikte çağrılır. */
  const buIstek = ++istekNo;
  mesajiGizle();
  sonGrafik = null;
  eleman("sonuc").innerHTML = '<p class="yukleniyor">Tablolar yükleniyor…</p>';
  let veri;
  try {
    veri = await verileriOku(durum.gen);
  } catch (hata) {
    if (buIstek !== istekNo) return;
    console.error(hata);
    eleman("sonuc").innerHTML = "";
    mesajGoster("hata", "Tablolar yüklenemedi. İnternet bağlantınızı kontrol edip sayfayı yenileyin.");
    return;
  }
  if (buIstek !== istekNo) return;  // bu arada yeni bir seçim yapıldı, onun sonucu gösterilecek

  const mutasyonlar = mutasyonListesi(veri);
  if (!mutasyonlar) {
    eleman("sonuc").innerHTML = "";
    return;
  }
  sonuclariGoster(mutasyonlar, veri);
}

function girdileriKaydet() {
  durum.girdiler[durum.gen].ad = eleman("mutasyon-adi").value;
  durum.girdiler[durum.gen].dizi = eleman("dizi").value;
}

function girdileriYukle() {
  eleman("mutasyon-adi").value = durum.girdiler[durum.gen].ad;
  eleman("dizi").value = durum.girdiler[durum.gen].dizi;
}

function girisFormunuGoster() {
  eleman("ad-formu").hidden = durum.giris !== "ad";
  eleman("dizi-formu").hidden = durum.giris !== "dizi";
}

function genNotunuGoster() {
  eleman("gen-notu").textContent = GEN_NOTU[durum.gen];
}

function baslat() {
  // Tarayıcı geri gelindiğinde eski seçimleri hatırlayabilir; durumu onlara göre ayarla
  durum.gen = document.querySelector('input[name="gen"]:checked').value;
  durum.giris = document.querySelector('input[name="giris"]:checked').value;

  for (const secenek of document.querySelectorAll('input[name="gen"]')) {
    secenek.addEventListener("change", () => {
      girdileriKaydet();
      durum.gen = secenek.value;
      girdileriYukle();
      genNotunuGoster();
      ekraniGuncelle();
    });
  }
  for (const secenek of document.querySelectorAll('input[name="giris"]')) {
    secenek.addEventListener("change", () => {
      durum.giris = secenek.value;
      girisFormunuGoster();
      ekraniGuncelle();
    });
  }
  eleman("ad-formu").addEventListener("submit", (olay) => {
    olay.preventDefault();
    ekraniGuncelle();
  });
  eleman("dizi-formu").addEventListener("submit", (olay) => {
    olay.preventDefault();
    ekraniGuncelle();
  });
  eleman("dizi").addEventListener("keydown", (olay) => {  // Ctrl+Enter ile de analiz et
    if (olay.key === "Enter" && (olay.ctrlKey || olay.metaKey)) {
      olay.preventDefault();
      ekraniGuncelle();
    }
  });
  eleman("ornek-dizi").addEventListener("click", async () => {
    const veri = await verileriOku(durum.gen);
    eleman("dizi").value = ornekDiziYukle(durum.gen, veri.referans);
    ekraniGuncelle();
  });

  let zamanlayici;
  window.addEventListener("resize", () => {  // pencere boyutu değişince grafiği yeniden çiz
    clearTimeout(zamanlayici);
    zamanlayici = setTimeout(() => {
      if (sonGrafik && eleman("grafik")) korunumGrafigi(eleman("grafik"), sonGrafik.veri, sonGrafik.kodonNo);
    }, 150);
  });

  girdileriYukle();
  girisFormunuGoster();
  genNotunuGoster();
  ekraniGuncelle();
}

baslat();
