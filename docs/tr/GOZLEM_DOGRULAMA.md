# cppwrf-verify-obs: bir koşunun yer gözlemleriyle doğrulanması

`cppwrf-verify-obs`, bir koşunun wrfout dosyalarını alanındaki ve dönemindeki yer gözlemleriyle karşılaştırır: 2 m
sıcaklık, çiy noktası ve nem, 10 m rüzgâr, basınç ve yağış; skorlar değişken, tahmin süresi ve istasyon başına
hesaplanır. Gözlemleri kendisi indirir (NOAA NCEI'nin ISD arşivi ya da Iowa Environmental Mesonet'in METAR arşivi)
veya sizin CSV dosyanızı okur. İngilizce sürüm ve tüm ayrıntılar için bkz. [VERIFY_OBS.md](../VERIFY_OBS.md).

```bash
cppwrf-verify-obs kosu/wrfout_d01_*                                  # alandaki bütün havalimanlarının METAR'ları
cppwrf-verify-obs kosu/wrfout_d01_* -o dogrulama --stations LTAC,LTBA,LTFM
cppwrf-verify-obs kosu/wrfout_d01_* --obs-source file --obs-file mgm.csv
cppwrf-verify-obs gpu/wrfout_d01_* --compare cpu/wrfout_d01_* --labels gpu-fp32,cpu-fp64
```

Yalnızca `numpy` ve `netCDF4` gerekir; grafikler düz SVG olarak yazılır.

## Gözlemler

- **`iem`** (varsayılan): Iowa Environmental Mesonet'in ASOS indirme servisindeki METAR / SPECI raporları, dünyanın
  her yerindeki havalimanları. Sıcaklık, çiy noktası, rüzgâr, hamle, QNH. ABD dışındaki METAR'larda yağış miktarı
  yoktur.
- **`isd`**: NOAA NCEI Integrated Surface Database, istasyon ve yıl başına bir Global Hourly CSV dosyası; SYNOP
  yağış miktarlarını (1-24 saat) da içerir. **NCEI bu dosyaları Ağustos 2025'te güncellemeyi bıraktı;** sonraki
  koşular için `iem` ya da kendi dosyanızı kullanın.
- **`file`**: kendi CSV dosyanız (`--obs-file`), örneğin MGM istasyon verisi.

**İstasyonlar.** `--stations auto` (varsayılan) NCEI'nin istasyon listesini (isd-history.csv) kullanır ve alanın
içindeki istasyonları alır: ISD için kaydı koşunun dönemini kapsayanları, IEM için koşudan önceki beş yılda rapor
vermiş ICAO kodlu olanları. `--stations LTAC,LTBA` istasyonları adlarıyla verir (`iem` için ICAO, `isd` için
`17130099999` gibi USAF+WBAN).

**İndirmeler** sunucuyu yormayacak biçimde yapılır: tek seferde bir istek, aralarında bekleme (`--pause`, 1 s), HTTP
429 / 5xx'te üstel geri çekilme (Retry-After'a uyarak), yalnızca alandaki istasyonlar ve koşunun dönemi. Her şey
önbelleğe (`--cache-dir`, varsayılan `$CPPWRF_OBS_CACHE`, o da yoksa `~/.cache/cppwrf/obs`) yazılır; aynı dönemi yeniden doğrulamak hiçbir şey indirmez, `--offline` yalnızca önbelleği
kullanır.

**Kendi dosyanız:** virgül, noktalı virgül ya da sekmeyle ayrılmış CSV (noktalı virgüllüde ondalık virgül olabilir),
istasyon ve zaman (UTC) başına bir satır:

```text
istasyon;tarih;enlem;boylam;yukseklik;sicaklik;nem;ruzgar_hizi;ruzgar_yonu;yagis;precip_hours
17130;2026-11-09 06:00;39,95;32,88;891;-1,5;78;2,0;90;0,4;6
```

Zorunlu sütunlar istasyon, zaman, enlem ve boylamdır. Birimler: °C, %, m/s, derece, hPa, mm. Yağış `yagis` +
`precip_hours` ya da `precip_1h`, `precip_6h`, `precip_24h` gibi sütunlarla verilir. Eksik değer: boş, `NA`, `M` ya
da `-9999`. İngilizce sütun adları (`station`, `time`, `lat`, `lon`, `elev`, `t2`, `td2`, `rh2`, `wspd`, `wdir`,
`gust`, `mslp`, `qnh`, `precip`, `precip_hours`) ve bazı Türkçe adlar (`istasyon`, `tarih`, `enlem`, `boylam`,
`yukseklik`, `sicaklik`, `nem`, `ruzgar_hizi`, `ruzgar_yonu`, `yagis`) geçerlidir. Bir istasyonun konumunu ve
yüksekliğini ilk satırı verir.

## Kalite kontrol

- ISD: kalite kodu 2, 3, 6 ya da 7 (şüpheli, hatalı) olan değerler atılır; koşul kodu 1, 5-8, I ya da J olan
  yağışlar da (hatalı, silinmiş, eksik ya da tamamlanmamış dönemler) atılır; iz yağış 0 mm sayılır.
- METAR: istasyonu, `ddhhmmZ` zamanı ya da hiç rüzgâr / sıcaklık / basınç grubu olmayan rapor reddedilir ve sayılır
  (`metar_error`); NIL raporlar da öyle. Yönü değişken rüzgâr yalnızca hız için sayılır; durgun rüzgâr 0 m/s'dir.
- Bütün kaynaklar: kaba sınırlar (T -90..60 °C, Td -100..40 °C, rüzgâr 0..75 m/s, basınçlar 850..1090 hPa, yağış
  0..500 mm); sıcaklıktan 0,5 K'den fazla yüksek çiy noktası atılır.

Her ret, nedenine göre `summary.md` ve `scores.json`'da sayılır.

## Model değerleri

- İstasyonun ızgaradaki kesirli konumu XLAT / XLONG'un çift doğrusal enterpolasyonunun tersinden bulunur (her
  projeksiyonda çalışır). Sınırdan `spec_bdy_width` nokta içindeki (gevşeme bölgesindeki) istasyonlar dışarıda
  kalır; değer dosyaların yanındaki ya da `../run` içindeki `namelist.input`'tan okunur, yoksa 5'tir (`--boundary` ile
  değişir). `--max-elev-diff`, yüksekliği model arazisinden çok farklı olan istasyonları da dışarıda bırakır.
- Çift doğrusal enterpolasyon (`--interpolation nearest`: en yakın nokta).
- T2, model arazisinin yüksekliğinden istasyonun yüksekliğine standart atmosfer gradyanıyla (6,5 K/km) taşınır
  (`--lapse-rate`; `--no-height-correction` kapatır). Çiy noktası ve nem wrf-python'ın td2 / rh2'sidir; rüzgâr COSALPHA / SINALPHA
  ile yere göre döndürülür; deniz seviyesi basıncı wrf-python'ın slp'sidir; QNH, PSFC ve arazi yüksekliğinden ICAO
  altimetre formülüyle hesaplanır; yağış, kova sayaçlarıyla birlikte RAINC + RAINSH + RAINNC'dir.
- Her çıktı zamanı için, o değişkeni içeren ve `--window` dakika (30) içindeki en yakın gözlem alınır (11:50'deki
  METAR 12:00'ı doğrular). N saatlik bir yağış miktarı, iki ucu da koşunun çıktı zamanıysa modelin aynı N saatlik
  birikimiyle karşılaştırılır.

## Skorlar

Sürekli değişkenler için çift sayısı, yanlılık (tahmin - gözlem), MAE, RMSE, Pearson korelasyonu ile gözlem ve tahmin
ortalamaları hesaplanır. Rüzgâr için vektör farkının RMSE'si (durgun rüzgâr dahil) ve, gözlenen hız en az
`--min-wind-dir` (1 m/s) iken, -180..180° aralığına getirilmiş yön farkının ortalaması (yanlılık) ile ortalama mutlak
değeri verilir. Yağış için birikim süresi (1, 3, 6, 12, 24 saat) ve eşik (0,1, 1, 5, 10, 25 mm) başına olumsallık
(contingency) tablosu ile POD, FAR, CSI, frekans yanlılığı ve ETS'nin yanı sıra yağış miktarlarının yanlılığı, MAE ve
RMSE'si hesaplanır. `--compare`, ikinci bir koşuyu tam olarak aynı tahmin-gözlem çiftleri üzerinde değerlendirir.

Çıktılar (`-o DIZIN`): `summary.md`, `scores_*.csv`, `contingency.csv`, `pairs.csv`, `stations.csv`, `scores.json`
ve `plots/` altında tahmin süresine göre skor grafikleri ile istasyon bazında yanlılık haritaları.

## Örnek: 9 km Türkiye örnek vakası, GPU FP32 ile CPU FP64

GFS 2026-11-08 18 UTC, 24 saat; 39,5° K, 33° D merkezli Lambert ızgarasında 9 km aralıklı 100 x 100 nokta, 45 düşey
seviye, WSM6 / Kain-Fritsch / YSU / Noah fiziği. Aynı vakanın GPU FP32 ve CPU FP64 koşuları, üç saatte bir (9 çıktı
zamanı) IEM METAR gözlemleriyle doğrulanmıştır. Alanın içinde (5 noktalık sınır bölgesinin dışında) 38 havalimanı
vardır; bunların 26'sı bu dönemde rapor vermiştir (890 rapor, hiçbiri elenmemiştir) ve 3156 çift elde edilmiştir.

| Değişken | n | yanlılık | MAE | RMSE | korelasyon | (CPU FP64: yanlılık / RMSE) |
|---|---|---|---|---|---|---|
| 2 m sıcaklık (°C) | 211 | +1,19 | 2,03 | 2,54 | 0,94 | +1,19 / 2,54 |
| 2 m çiy noktası (°C) | 211 | -2,26 | 2,87 | 3,58 | 0,79 | -2,27 / 3,58 |
| 2 m bağıl nem (%) | 211 | -11,9 | 14,3 | 18,0 | 0,80 | -11,9 / 18,0 |
| 10 m rüzgâr hızı (m/s) | 211 | +0,49 | 1,22 | 1,61 | 0,55 | +0,48 / 1,61 |
| 10 m rüzgâr vektörü (m/s) | 180 | | | 2,58 | | 2,57 |
| 10 m rüzgâr yönü (derece) | 157 | +0,3 | 48,3 | | | +0,3 / MAE 48,4 |
| QNH (hPa) | 211 | -0,29 | 0,72 | 0,89 | 0,91 | -0,29 / 0,89 |

İki koşunun skorları en çok 0,01 (rüzgâr yönünün MAE'sinde 0,1°) farklıdır: tek bir istasyon ve zamanda tahminleri
en çok 0,46 K (T2), 0,14 m/s (rüzgâr hızı) ve 0,01 hPa (QNH) ayrışır; bu, tahmin hatalarının çok altındadır. ABD
dışındaki METAR'lar yağış miktarı içermediği için bu örnekte yağış skoru yoktur (yağış skorlarını birim testler
denetler).

## Python'dan

```python
from cppwrf import verify_obs
sonuc = verify_obs.verify("kosu/wrfout_d01_*", obs_source="iem", output_dir="dogrulama")
sonuc["overall"]["kosu"]["t2"]["rmse"]
```

## Testler

`python3 -m unittest discover -s python/tests -p test_verify_obs.py` (ctest `verify_obs`, etiket `unit`, ağ erişimi
gerektirmez): kaydedilmiş gerçek raporlarda ISD ve METAR okuyucuları, CSV okuyucu, bilinen yanıtlı skorlar, istasyon
konumları ve bilinen hatalı sentetik gözlemlere karşı sentetik wrfout dosyalarının bütün doğrulaması.
`CPPWRF_NETWORK_TESTS=1` küçük bir ISD ve IEM indirmesi ekler.
