# CPPWRF hızlı başlangıç

## Docker ile tek komut

Docker kurulu bir x86-64 makinede ABD'nin güneydoğusu için üç saatlik örnek tahmini çalıştırın.

```bash
docker run --rm -v "$PWD/out:/out" ghcr.io/xassemblianist/cppwrf:latest-cpu quickstart
```

NVIDIA GPU için NVIDIA Container Toolkit ve CUDA 13.0 uyumlu bir sürücü gerekir (Linux'ta 580.65.06 veya üstü).
CUDA imgesi sm_75 (T4, RTX 20xx), sm_80, sm_86, sm_89, sm_90 ve sm_120 GPU'ları için derlenmiştir.

```bash
docker run --rm --gpus all -v "$PWD/out:/out" ghcr.io/xassemblianist/cppwrf:latest-cuda quickstart
```

Harita `out/slp_t2_d01.png` dosyasına yazılır. Her koşunun NetCDF dosyaları ve günlükleri yeni bir
`out/forecast.*/` dizininde saklanır. İlk koşu NOAA GFS'den yaklaşık 1 GB veri ve UCAR'dan 143 MiB'lik
coğrafi veri arşivini indirir (açıldığında yaklaşık 1,5 GiB). Veriler `out/` altında sonraki koşular için
saklanır. Birkaç GB, uzun koşular için daha fazla boş disk alanı ayırın.
Örnek, arşivdeki 12 Ekim 2026 00 UTC GFS çevrimini kullanır. Başka bir çevrim için imge adından önce
`-e GFS_DATE=YYYYMMDD -e GFS_CYCLE=HH` ekleyin.

Kapsayıcı root olarak çalışır; Linux'ta `out/` içindeki dosyalar root'a ait olur. Dosyaların size ait olması için
önce `out` dizinini oluşturun ve imge adından önce `--user "$(id -u):$(id -g)"` ekleyin.

Altı saatlik tahmin için `quickstart` komutundan sonra `--hours 6` ekleyin (1 ile 24 arasında tam sayı).
CPU imgesi `--mode cpu-fp64` (varsayılan) ve `--mode cpu-fp32` kiplerini içerir. CUDA imgesinde
`gpu-fp32` (varsayılan), `gpu-fp64` ve `cpu-fp64` bulunur. İmgeler WPS 4.6.0 (iki resmî düzeltmeyle; liste
`/opt/weather/notices/README.md` dosyasında), WRF 4.8.0 koşu tabloları, CPPWRF'nin `real.exe` karşılığı ve harita
için gereken Python paketleriyle gelir. Koşu iki alan içerir (15 km ve 5 km'lik iç alan).

İmgelerin nasıl denetlendiği: yayın iş akışı iki imgeyi GPU'suz bir makinede derler, CPU imgesindeki iki derlemenin
ve CUDA imgesindeki `cpu-fp64` derlemesinin küçük öz denetimini (`examples/selftest`) ağ erişimi olmadan çalıştırır ve
WPS programlarının kitaplıklarını bulduğunu denetler. İmgeler doğrulama takımından geçirilmemiştir; GPU derlemeleri
iş akışında çalıştırılmaz.

CPU imgesi, WRF referans derlemelerinin sistemi olan Debian 13'tür (GCC 14, glibc 2.41) ve aynı katı kayan nokta
ayarlarıyla derlenir. WRF 4.8.0 ile bit bit özdeşlik her namelist için değil, [STATUS.md](../STATUS.md) ve
[FP32_IDENTITY.md](../FP32_IDENTITY.md) belgelerindeki doğrulanmış yapılandırmalar için geçerlidir. FP32 derlemeleri
glibc 2.41'in tek duyarlıklı işlevlerini içinde taşır; sonuçları imgenin libm'ine bağlı değildir. CUDA imgesi
Ubuntu 24.04'tür (glibc 2.39) ve FP64 derlemelerinin ana makine kodu bu libm'i çağırır: bit bit özdeşliğe
güvenmeden önce oradaki `gpu-fp64` veya `cpu-fp64` sonuçlarını `cppwrf-compare` ile bir referansla karşılaştırın.

## Docker olmadan

Bu sayfa, GFS analizinden 3 saatlik bir tahminin haritasına dört adımda ulaşır: WPS, `cppwrf-realexe` (real.exe
yerine), `cppwrf-wrf` (wrf.exe yerine) ve bir çizim. Elinizde hazır bir WRF koşu dizini varsa yalnızca 3. adım
yenidir: `wrf.exe`'yi nerede çalıştırıyorsanız `cppwrf-wrf`'yi (ya da tek komutla `cppwrf run`'ı) orada çalıştırın.
İngilizce sürüm için bkz. [QUICKSTART.md](../QUICKSTART.md).

## Gerekenler

- **Kurulu bir CPPWRF** ([KURULUM.md](KURULUM.md)), `bin/` dizini `PATH`'te olacak şekilde.
- **Derlenmiş bir WPS 4.6:** `geogrid.exe`, `ungrib.exe`, `metgrid.exe`.
- **WPS'in düşük çözünürlüklü coğrafi verisi.** WPS indirme sayfasındaki `geog_low_res_mandatory.tar.gz` dosyasını
  indirip açın.
- **WRF v4.8.0 kaynak ağacı:** `run/` dizinindeki fizik tabloları için. Noah-MP kullanılıyorsa `run/` dizininde bulunmayan `NoahmpTable.TBL` dosyasını `phys/noahmp/parameters/` dizininden alın.
- **`curl`, `tcsh` ve `ncdump`:** indirme, `link_grib.csh` ve `met_em` başlıkları için.
- **Python 3** (`netCDF4`, `numpy`; harita için `matplotlib`).
- **İnternet bağlantısı:** yaklaşık 500'er MB'lık iki GFS dosyası için.

## Tek komutla

```bash
export CPPWRF=/yol/CPPWRF
export WPS_DIR=/yol/WPS WRF_DIR=/yol/WRF-4.8.0 GEOG_DIR=/yol/WPS_GEOG_LOW_RES
MODE=gpu-fp32 "$CPPWRF/examples/quickstart/run.sh" ~/hb        # ya da MODE=cpu-fp64, gpu-fp64
```

Vaka, WRF'nin kendi varsayılan vakasıdır:

- WPS 4.6'nın varsayılan `namelist.wps` alanları: ABD'nin güneydoğusunda 15 km aralıklı 150 x 130 noktalık bir alan
  ve içinde 5 km aralıklı 220 x 214 noktalık iki yönlü bir iç alan;
- WRF'nin `test/em_real/namelist.input` dosyası (`physics_suite = 'CONUS'`);
- 3 saatlik bir tahmin.

`run.sh` betiğinin tarihini, UTC çevrimini veya süresini değiştirmek için `GFS_DATE`, `GFS_CYCLE` veya
`FORECAST_HOURS` değişkenlerini ayarlayın. Aşağıdaki adımları kendi vakanızda elle de uygulayabilirsiniz.

## 1. WPS

```bash
mkdir -p ~/hb/wps && cd ~/hb/wps
ln -sfn "$GEOG_DIR" geog-data
sed 's|GEOG_DIR|geog-data|' "$CPPWRF/examples/quickstart/namelist.wps" > namelist.wps
ln -sfn "$WPS_DIR/geogrid" geogrid
ln -sfn "$WPS_DIR/metgrid" metgrid
ln -sf "$WPS_DIR/ungrib/Variable_Tables/Vtable.GFS" Vtable
for h in 000 003; do
  curl -sfo gfs.f$h https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.20261012/00/atmos/gfs.t00z.pgrb2.0p25.f$h
done
"$WPS_DIR/link_grib.csh" gfs.f
"$WPS_DIR/geogrid.exe" && "$WPS_DIR/ungrib.exe" && "$WPS_DIR/metgrid.exe"
```

Bu adımda değişen bir şey yok; CPPWRF, WPS'in yerini almaz. Başka bir tarih için her iki namelist'teki tarihleri
değiştirin.

## 2. cppwrf-realexe: wrfinput ve wrfbdy

```bash
mkdir -p ~/hb/run && cd ~/hb/run
cp "$CPPWRF/examples/quickstart/namelist.input" .
ln -sf ~/hb/wps/met_em.d0* .
ncdump -h "$(find . -maxdepth 1 -name 'met_em.d01.*.nc' | sort | head -n 1)" | grep -E 'num_metgrid_levels =|:NUM_LAND_CAT ='
```

Bu değerleri `namelist.input` dosyasındaki `num_metgrid_levels` ve `num_land_cat` alanlarına yazın. FP64 için `--precision double` kullanın.

```bash
cppwrf-realexe --precision float
```

`cppwrf-realexe`, real.exe'nin yazdığı `wrfinput_d01`, `wrfinput_d02` ve `wrfbdy_d01` dosyalarını yazar; bu dosyalar
CPPWRF'nin testlerinde real.exe'ninkilerle bit bit özdeştir ([REAL.md](../REAL.md)). `rsl.out.0000` ve
`rsl.error.0000` günlükleri `real_em: SUCCESS COMPLETE REAL_EM INIT` satırıyla biter. İsterseniz WRF'nin kendi real.exe'sini
de kullanabilirsiniz.

real.exe'de olduğu gibi `num_metgrid_levels` ve `num_land_cat`, met_em dosyalarındaki değerlerle aynı olmalıdır.
`examples/quickstart/run.sh` bunları ilk met_em dosyasından okur.

## 3. cppwrf-wrf: tahmin

```bash
for f in "$WRF_DIR"/run/*; do case ${f##*/} in namelist.input|*.exe|README*) ;; *) ln -sfn "$f" . ;; esac; done
cppwrf-check namelist.input          # isteğe bağlı: bu namelist'in hangi seçenekleri destekleniyor?
cppwrf-wrf --mode gpu-fp32           # ya da cpu-fp64 --threads $(nproc), gpu-fp64
```

`cppwrf-wrf`, `namelist.input` dosyasını okur ve WRF'nin dosyalarını koşu dizinine, WRF'nin adlarıyla yazar:

- her iki alan için saatte bir `wrfout_d0N_<tarih>` dosyası;
- `Timing for main` satırlarını içeren `rsl.out.0000` ve `rsl.error.0000` günlükleri.

Son satır `d01 2026-10-12_03:00:00 wrf: SUCCESS COMPLETE WRF` olur. WRF koşularını denetleyen betikleriniz değişmeden
çalışır:

```bash
grep -q "SUCCESS COMPLETE WRF" rsl.out.0000 && echo bitti
```

CPPWRF'nin desteklemediği bir seçenek, koşuyu en başta durdurur. İleti seçeneğin adını, değerini ve desteklenen
değerleri söyler; çıkış durumu sıfırdan farklıdır. Böyle bir seçenek hiçbir zaman sessizce yok sayılmaz.

Varsayılan `gpu-fp32` derlemesi özdeşlik kipini kullanır. Hızlı kip için
`-DCPPWRF_CUDA_FP32_IDENTITY=OFF` ile derleyin. Kendi makinenizin hızını [cppwrf-bench](../TOOLS.md) ölçer.

## 4. Harita

```bash
python3 "$CPPWRF/examples/quickstart/plot.py" ~/hb/run      # ~/hb/run/slp_t2_d01.png
```

Çizim, `cppwrf` Python paketini kullanır ([PYTHON.md](../PYTHON.md)):

```python
import cppwrf
from cppwrf import diagnostics as dg

ds = cppwrf.open_wrfout("~/hb/run")
slp = dg.slp(ds)                      # deniz seviyesi basıncı (hPa), wrf-python'daki yöntemle
t2 = dg.t2_celsius(ds)                # 2 m sıcaklığı (°C)
yagis = dg.precip_accum(ds, hours=1)  # saatlik yağış (mm)
```

## Sonraki adımlar

- [MIGRATING_FROM_WRF.md](../MIGRATING_FROM_WRF.md): neyin aynı kaldığı, desteklenen tüm seçenekler, kendi WRF
  koşunuzu CPPWRF ile karşılaştırma (`cppwrf-compare`).
- [FAQ.md](../FAQ.md): sık sorulan sorular (bit bit özdeşlik, FP32, GPU'lar, alan boyutları, hata bildirimi).
- [GLOSSARY.md](../GLOSSARY.md): belgelerde geçen terimler.
- [USER_GUIDE.md](../USER_GUIDE.md): geri kalan her şey (yapılandırma anahtarları, iç alanlar, yeniden başlatma, çıktı
  akışları).
