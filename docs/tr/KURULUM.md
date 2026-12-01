# CPPWRF kurulumu

Bu belge, temiz bir Debian ya da Ubuntu sisteminde CPPWRF'i derleyip kurmayı ve kurulumun doğru çalıştığını
denetlemeyi anlatır. Ayrıntılı İngilizce sürümü [../INSTALL.md](../INSTALL.md)'dir. Gerçek veriyle ilk tahmin için
[HIZLI_BASLANGIC.md](HIZLI_BASLANGIC.md)'ye geçin.

## Hangi derleme?

Aynı kaynak ağacından dört derleme türü (*flavour*) çıkar. İstediğiniz kadarını aynı dizine kurabilirsiniz;
`cppwrf-wrf --mode` çalışırken hangisinin kullanılacağını seçer.

| Derleme | CMake bayrakları | Ne için |
|---|---|---|
| `cpu-fp64` | `-DCPPWRF_ENABLE_CUDA=OFF -DCPPWRF_DOUBLE=ON` | CPU'da FP64. [STATUS.md](../STATUS.md)'deki doğrulanmış yapılandırmalarda WRF v4.8.0 real*8 ile tolerans 0'da bit bit özdeş. GPU gerekmez. |
| `gpu-fp64` | `-DCPPWRF_ENABLE_CUDA=ON -DCPPWRF_DOUBLE=ON` | Bir NVIDIA GPU'da FP64. Doğrulanmış yapılandırmalarda WRF v4.8.0 real*8 ve `cpu-fp64` ile tolerans 0'da bit bit özdeş. |
| `gpu-fp32` | `-DCPPWRF_ENABLE_CUDA=ON -DCPPWRF_DOUBLE=OFF` | `cpu-fp32` ile, [FP32_IDENTITY.md](../FP32_IDENTITY.md)'deki doğrulanmış vakalarda da WRF v4.8.0 real*4 ile tolerans 0'da bit bit özdeş. Tek bir NVIDIA GPU'da çalışır. |
| `gpu-fp32` (hızlı, isteğe bağlı) | `-DCPPWRF_ENABLE_CUDA=ON -DCPPWRF_DOUBLE=OFF -DCPPWRF_CUDA_FP32_IDENTITY=OFF` | Hızlı FP32 kipi (FMA, CUDA matematik kitaplığı). WRF ile bitlerle değil hata normlarıyla karşılaştırılır; çoğu yapılandırmada WRF real*8'den sapması stok WRF real*4 düzeyindedir ([FP32_ACCURACY.md](../FP32_ACCURACY.md)). `gpu-fp32` adıyla kurulur. |
| `cpu-fp32` | `-DCPPWRF_ENABLE_CUDA=OFF -DCPPWRF_DOUBLE=OFF` | [FP32_IDENTITY.md](../FP32_IDENTITY.md)'deki doğrulanmış vakalarda WRF v4.8.0 real*4 ile tolerans 0'da bit bit özdeş. GPU gerekmez. |

Doğrulanmış FP64 koşuları, tek süreçli WRF v4.8.0 ile (`gfortran` 14.2, glibc 2.41, `-r8` ve gerektiğinde
`-fdefault-double-8`) tolerans 0'da eşleşir. FP32 özdeşlik koşuları aynı araç zinciriyle varsayılan real*4
WRF'yi kullanır. [Durum](../STATUS.md) ve [FP32 örnekleri](../FP32_IDENTITY.md) kapsamı verir.
v1.3.0 makale kıyaslamasında (`9f9bb77`, RTX PRO 6000 Blackwell, geçmiş çıktısı kapalı) özdeşlik kipi,
kararlı adım ölçümünde hızlı kipten %2,1–%18,0 daha uzun sürer (özdeşlik süresi / hızlı kipin süresi − 1).

## Gerekli paketler

Bit bit aynılık ispatları Debian 13 üzerinde yapıldı (gcc 14.2, glibc 2.41):

```bash
sudo apt install build-essential gcc-14 g++-14 cmake libnetcdf-dev zlib1g-dev libhdf5-dev python3 python3-netcdf4 python3-numpy git
```

Ubuntu 24.04'te de aynı paketler var (`g++-14` "universe" deposunda). Gerekenler şunlar:

- **C++20 derleyicisi.** İspatlarda g++ 14.2 kullanıldı; g++ 11-14 sorunsuz çalışıyor. CPPWRF'in aritmetiği
  gfortran'ınkini birebir izlediği için GNU derleyicileri kullanın; clang denenmedi.
- **CMake 3.24 ya da üstü.** OpenMP g++ ile birlikte gelir.
- **NetCDF-C ve başlık dosyaları** (`libnetcdf-dev`).
- **Python 3, `numpy` ve `netCDF4`:** araçlar için.
- **GPU derlemeleri için CUDA Toolkit 12.1 ya da üstü ve hesaplama yeteneği (compute capability) 7.0 (Volta) ya da
  üstü bir NVIDIA GPU.** Toplu kernel başlatmaları 32 KB'a kadar kernel parametresi geçirir; daha eski araç takımları
  ve GPU'lar (4 KB sınırı) bunu reddeder.
  - Derleme CUDA 12.4, 13.0 ve 13.1 ile denendi.
  - sm_120 (Blackwell) için CUDA 12.8 ya da üstü gerekir.
  - nvcc'nin kabul etmediği yeni bir g++ varsa `-DCMAKE_CUDA_HOST_COMPILER=g++-13` verin.

## Derleme

```bash
git clone https://github.com/Xassemblianist/CPPWRF.git && cd CPPWRF

cmake -S . -B build-cpu -DCMAKE_BUILD_TYPE=Release -DCPPWRF_ENABLE_CUDA=OFF -DCPPWRF_DOUBLE=ON
cmake --build build-cpu -j "$(nproc)"

# GPU derlemeleri (bu makinedeki GPU için; başka GPU'lar için CMAKE_CUDA_ARCHITECTURES verin;
# varsayılan FP32 özdeşlik derlemesidir, hızlı kip için -DCPPWRF_CUDA_FP32_IDENTITY=OFF ekleyin)
cmake -S . -B build-gpu-dp -DCMAKE_BUILD_TYPE=Release -DCPPWRF_ENABLE_CUDA=ON -DCPPWRF_DOUBLE=ON
cmake --build build-gpu-dp -j "$(nproc)"
cmake -S . -B build-gpu -DCMAKE_BUILD_TYPE=Release -DCPPWRF_ENABLE_CUDA=ON -DCPPWRF_DOUBLE=OFF
cmake --build build-gpu -j "$(nproc)"

ctest --test-dir build-cpu -L unit --output-on-failure
```

CUDA derlemesi uzun sürer ve iş başına birkaç GB bellek ister. Bellek azsa `-j 4` ya da daha az kullanın.

### Önemli CMake seçenekleri

| Seçenek | Varsayılan | Anlamı |
|---|---|---|
| `CMAKE_CUDA_ARCHITECTURES` | `native` | Hangi GPU'lar için derleneceği. Başka makinelerde çalışacaksa listeleyin, ör. `80;86;89;90;120`. |
| `CPPWRF_NATIVE` | `ON` | `-march=native`. Başka işlemcilerde çalışacak ikili dosyalar için `OFF` verin; sonuçlar değişmez. |
| `CPPWRF_PORTABLE_LIBMVEC` | `ON` | glibc'nin vektör `log` / `log10` işlevlerini her işlemcide Intel'deki gibi hesaplar. |
| `CPPWRF_CUDA_GLIBC_MATH` | `ON` | FP64 GPU derlemesinde glibc'nin matematik işlevlerini GPU'da çalıştırır. |
| `CPPWRF_CUDA_FP32_IDENTITY` | `ON` | Yalnız CUDA FP32 (`CPPWRF_CUDA_GLIBC_MATH=ON` gerekir): `ON` (varsayılan), CPU FP32 derlemesinin sonucunu GPU'da bit bit aynen verir ([FP32_IDENTITY.md](../FP32_IDENTITY.md)'deki vakalarda WRF real*4'ünkü). `OFF`: isteğe bağlı hızlı kip (FMA birleştirmesi, CUDA matematik kitaplığı; [FP32_ACCURACY.md](../FP32_ACCURACY.md)). İkisi de `gpu-fp32` adıyla kurulur. |

Son üç seçenek neden var? WRF'nin sonucu, matematik işlevlerinin son bitine kadar nasıl yuvarlandığına bağlıdır:

- **`CPPWRF_PORTABLE_LIBMVEC`:** gfortran, vektörleştirdiği döngülerde glibc'nin libmvec kitaplığını çağırır.
  libmvec'in `log` işlevi Intel'de ve AMD'de son bitte farklı sonuç verir. Başvuru WRF koşuları Intel'de yapıldı,
  bu yüzden `ON`, AMD'de de Intel'deki sonucu üretir.
- **`CPPWRF_CUDA_GLIBC_MATH`:** `ON`, glibc'nin matematik algoritmalarını GPU'ya taşır. Doğrulanmış FP64
  karşılaştırmalarında bu ayar kullanılır. Ölçüm koşulları ve sonuçları [STATUS.md](../STATUS.md) dosyasında yer alır.
- **`CPPWRF_CUDA_FP32_IDENTITY`:** `ON` (varsayılan) FP32 GPU derlemesinde her çekirdekte FMA birleştirmesini kapatır
  ve glibc 2.41'in float işlevlerini GPU'da çalıştırır; böylece `gpu-fp32`, `cpu-fp32` ile bit bit özdeş sonuç verir.
  `OFF` isteğe bağlı hızlı kiptir (FMA birleştirmesi ve CUDA'nın matematik kitaplığı; [FP32_ACCURACY.md](../FP32_ACCURACY.md)).

x86-64 FP32 derlemeleri float işlevleri için sistemin libm'ini çağırmaz: glibc 2.41'in işlevleri programın içindedir
(tek argümanlılar her float girdide, `powf` ve `atan2f` 2^32 argüman çiftinde ve özel değerlerde glibc 2.41 ile aynı
çıktığı denetlenmiş hâlleriyle). Bu yüzden `cpu-fp32`, [FP32_IDENTITY.md](../FP32_IDENTITY.md)'deki doğrulanmış
vakalarda başka glibc sürümlerinde de WRF real*4'ün bitlerini verir (Ubuntu 24.04'te, glibc 2.39 ile derlenmiş ikili
dosyalarla denendi).

`-ffast-math`, `-Ofast`, `--use_fast_math` gibi sonucu değiştiren bayraklar yapılandırma hatası verir.

## Kurulum

```bash
cmake --install build-cpu --prefix "$HOME/cppwrf"     # build-gpu-dp ve build-gpu de aynı dizine kurulabilir
export PATH="$HOME/cppwrf/bin:$PATH"
```

Kurulan dosyalar:

- `bin/`: her derleme için `cppwrf-<derleme>` (`cppwrf` sonuncusuna bağlantıdır), `cppwrf_real` (real.exe) ve
  `cppwrf-run`, `cppwrf-wrf`, `cppwrf-realexe`, `cppwrf-check`, `cppwrf-compare`, `cppwrf-bench`, `cppwrf-fit`, `cppwrf-post`, `cppwrf-verify-obs` araçları;
- `share/cppwrf/`: veriler (RRTMG tabloları, WRF G/Ç şeması), çevirici, Python paketi ve örnekler;
- `share/doc/cppwrf/`: belgeler ve lisanslar.

Kurulan programlar verilerini kendi konumlarından bulur, yani kaynak ağacı silinebilir. Başka bir yer göstermek
için `CPPWRF_DATA_DIR` ortam değişkenini kullanın. WRF'nin fizik tabloları (`LANDUSE.TBL`, `RRTM_DATA` vb.) CPPWRF'e
dahil değildir; WRF v4.8.0 kaynağının `run/` dizininden gelir, ama WRF'yi derlemeniz gerekmez.

## Kurulumu denetleme

```bash
$HOME/cppwrf/share/cppwrf/examples/selftest/run.sh cpu-fp64        # GPU için: gpu-fp64, gpu-fp32
```

Bu betik, `cppwrf-wrf` ile 10 x 10 x 10 noktalık, 5 adımlık küçük bir em_quarter_ss koşusu yapar. Son çıktının
değerlerinden bir SHA-256 özeti hesaplar. FP64 derlemeleri tam olarak şu özeti vermelidir:

```
selftest cpu-fp64: 1c771835584e049d54934c255fb2a6db152c615e3601bb6d52d25682fce9b993 (...)
PASS: identical to the reference values (expected_fp64.txt)
```

`gpu-fp64` de aynı özeti verir, çünkü varsayılan katı ayarlarla `cpu-fp64` ile bit bit özdeştir. `gpu-fp32` için referans özeti yoktur; koşunun
başarıyla ve sonlu değerlerle bittiği denetlenir. Özet dosyanın baytlarını değil değerleri kapsadığı için NetCDF
sürümünden etkilenmez.

## Hazır paketler ve kapsayıcılar

- **Sürüm paketleri.** Her derleme için bir `.tar.gz` vardır, ör. `cppwrf-1.7.0-cpu-fp64-linux-x86_64.tar.gz`.
  Açıp `bin/` dizinini kullanmanız yeterli. Debian 13'te derlendikleri için glibc 2.38+, GCC 13.2+ libstdc++ ve
  Debian 13'ün NetCDF kitaplığı (`libnetcdf22`) gerekir. GPU paketleri ayrıca uygun bir NVIDIA sürücüsü (CUDA 12.8
  için 570+) ve CUDA çalışma kitaplığı (`libcudart`) ister.
- **Kapsayıcılar.** `packaging/docker/Dockerfile.cpu`, `Dockerfile.cuda` ve `packaging/apptainer/*.def`:

  ```bash
  docker build -f packaging/docker/Dockerfile.cuda -t cppwrf:cuda .
  docker run --rm --gpus all -u "$(id -u):$(id -g)" -v "$PWD/vaka:/work" cppwrf:cuda cppwrf-wrf --mode gpu-fp32
  ```

  Hazır imgeler `ghcr.io/xassemblianist/cppwrf:latest-cpu` ve `:latest-cuda` adlarıyla yayımlanır
  ([HIZLI_BASLANGIC.md](HIZLI_BASLANGIC.md)). CUDA imgesi Ubuntu 24.04'tür (glibc 2.39): FP32 derlemeleri bu libm'e
  bağlı değildir, ama FP64 sonuçlarını bit bit özdeşliğe güvenmeden önce `cppwrf-compare` ile bir referansla
  karşılaştırın.

## Sık karşılaşılan sorunlar

| Belirti | Çözüm |
|---|---|
| `netcdf.h: No such file` | `sudo apt install libnetcdf-dev` |
| `'-ffast-math' changes the floating-point results` | Bayrağı kaldırın; ortamdaki `CXXFLAGS`'a da bakın. |
| `Unsupported gpu architecture 'compute_120'` | CUDA 12.8'den eski: mimari listesinden 120'yi çıkarın. |
| `unsupported GNU version` | `-DCMAKE_CUDA_HOST_COMPILER=g++-13` verin ya da daha yeni bir CUDA kurun. |
| Derleme sırasında nvcc ölüyor | Daha az paralel iş: `-j 2`. |
| `libnetcdf.so.22` bulunamıyor | Hazır paket başka bir dağıtımda: kaynaktan derleyin ya da kapsayıcı kullanın. |
| `cannot open .../wrf_schema/wrf-4.8.0.tsv` | `CPPWRF_DATA_DIR`'i `share/cppwrf/data` dizinine ayarlayın. |
| `a cppwrf binary for mode gpu-fp64 was not found` | O derleme kurulu değil: kurun ya da `--exe` ile gösterin. |
| Öz-denetimin özeti farklı | Sonucu değiştiren bir bayrak ya da GNU dışı bir derleyici kullanılmıştır. Varsayılanlarla yeniden derleyin; sorun sürerse bildirin (../FAQ.md). |
