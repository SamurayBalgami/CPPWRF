# CPPWRF kurulumu

Bu belge, temiz bir Debian ya da Ubuntu sisteminde CPPWRF'yi kurmayı (kaynaktan derleme, hazır sürüm paketi ya da
kapsayıcı) ve kurulumu öz denetimle doğrulamayı anlatır. Ayrıntılı İngilizce sürüm için bkz.
[INSTALL.md](../INSTALL.md). Gerçek veriyle ilk tahmin için [HIZLI_BASLANGIC.md](HIZLI_BASLANGIC.md) belgesine geçin.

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

WRF referans derlemeleri, yani bit bit özdeşliğin denetlendiği sistem, Debian 13'tür (gcc 14.2, glibc 2.41):

```bash
sudo apt install build-essential gcc-14 g++-14 cmake libnetcdf-dev zlib1g-dev libhdf5-dev python3 python3-netcdf4 python3-numpy git
```

Ubuntu 24.04'te de aynı paketler vardır (GCC 14 `universe` deposundadır). GCC 14'ü kullanmak için ilk yapılandırmada
`-DCMAKE_C_COMPILER=gcc-14 -DCMAKE_CXX_COMPILER=g++-14` verin. Gerekenler:

- **Bir C ve bir C++20 derleyicisi.** Doğrulanmış derlemeler g++ 14.2 kullanır; g++ 11-14'ün çalıştığı bilinir.
  CPPWRF'nin aritmetiği gfortran'ınkini birebir izlemelidir, bu yüzden GNU derleyicileri kullanın; clang denenmedi.
- **CMake 3.24 ya da üstü** ve **OpenMP** (g++ ile gelir).
- **NetCDF-C, zlib ve HDF5 C geliştirme başlıkları.** Paralel NetCDF-4 sıkıştırması HDF5 C başlıklarını kullanır.
- **Python 3, `numpy` ve `netCDF4`:** araçlar için. Namelist çeviricisi yalnızca Python'un standart kitaplığını
  kullanır.
- **GPU derlemeleri için CUDA Toolkit 12.1 ya da üstü ve hesaplama yeteneği (compute capability) 7.0 (Volta) ya da
  üstü bir NVIDIA GPU.** CPPWRF'nin toplu GPU çekirdeği (kernel) başlatmaları 32 KB'a kadar parametre geçirir; daha
  eski araç takımları ve GPU'lar (4 KB sınırı) bunu reddeder.
  - CUDA derlemesinin tamamı CUDA 12.4, 13.0 ve 13.1 ile derlenir.
  - Doğrulanmış CUDA yapılandırmaları sm_75 (Tesla T4), sm_80 (A100), sm_89 (L4) ve sm_120 (RTX PRO 6000 Blackwell)
    üzerinde çalıştı.
  - sm_120 için CUDA 12.8 ya da üstü gerekir.
  - nvcc, ana makinedeki g++'yı kabul etmelidir: CUDA 12.4 en çok g++ 13'ü, CUDA 12.8 ve 13.x g++ 14'ü kabul eder.
    Varsayılan g++ daha yeniyse uyumlu bir derleyiciyi `-DCMAKE_CUDA_HOST_COMPILER` ile seçin (ör. `g++-13`).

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

CUDA derlemesi uzun sürer ve iş başına birkaç GB bellek gerektirir. Bellek kısıtlıysa `-j 4` ya da daha düşük bir
değer kullanın.

### Önemli CMake seçenekleri

| Seçenek | Varsayılan | Anlamı |
|---|---|---|
| `CPPWRF_ENABLE_CUDA` | nvcc bulunursa `ON` | CPU'da OpenMP yerine CUDA arka ucu (tek GPU). |
| `CPPWRF_DOUBLE` | `OFF` | `ON`: FP64. `OFF`: FP32. |
| `CMAKE_CUDA_ARCHITECTURES` | `native` | Hangi GPU'lar için derleneceği; `native`, derleme makinesinin GPU'sudur. Başka makinelerde çalışacaksa listeleyin, ör. `80;86;89;90;120`. |
| `CPPWRF_NATIVE` | `ON` | `-march=native`. Başka işlemcilerde çalışacak ikili dosyalar için `OFF` verin; sonuçlar değişmez. |
| `CPPWRF_PORTABLE_LIBMVEC` | `ON` | glibc'nin vektör `log` / `log10` işlevlerini seçilen üreticinin (varsayılan Intel) hesapladığı gibi hesaplar (aşağıya bakın). |
| `CPPWRF_LIBMVEC_VENDOR` | `intel` | `intel` ya da `amd`: taşınabilir vektör işlevlerinin hangi üreticinin sonuçlarını izleyeceği (aşağıya bakın). |
| `CPPWRF_CUDA_GLIBC_MATH` | `ON` | FP64 GPU derlemesinde glibc'nin matematik işlevlerini GPU'da çalıştırır. |
| `CPPWRF_CUDA_FP32_IDENTITY` | `ON` | Yalnız CUDA FP32 (`CPPWRF_CUDA_GLIBC_MATH=ON` gerekir): `ON` (varsayılan), CPU FP32 derlemesinin sonucunu GPU'da bit bit aynen verir ([FP32_IDENTITY.md](../FP32_IDENTITY.md)'deki vakalarda WRF real*4'ünkü). `OFF`: isteğe bağlı hızlı kip (FMA birleştirmesi, CUDA matematik kitaplığı; [FP32_ACCURACY.md](../FP32_ACCURACY.md)). İkisi de `gpu-fp32` adıyla kurulur. |
| `CMAKE_INSTALL_PREFIX` | `/usr/local` | `cmake --install` komutunun dosyaları koyduğu yer. |

Son dört seçenek neden var? WRF'nin sonucu, matematik işlevlerinin son bitine kadar nasıl yuvarlandığına bağlıdır:

- **`CPPWRF_PORTABLE_LIBMVEC`:** gfortran, vektörleştirdiği döngülerde glibc'nin libmvec kitaplığını çağırır.
  libmvec'in `log` ve `log10` işlevleri, son biti Intel ve AMD işlemcilerde farklı çıkan yaklaşık ters (reciprocal)
  komutunu kullanır. Referans WRF koşuları Intel'de yapıldı. `ON` (varsayılan), bu iki işlevi her işlemcide
  `CPPWRF_LIBMVEC_VENDOR` ile seçilen üreticideki (varsayılan Intel) gibi hesaplar; böylece doğrulanmış CPU vakaları
  AMD işlemcilerde de Intel'de yapılmış referansları verir. `OFF`, CPU'nun FP64 `log` / `log10` işlevleri için
  makinenin kendi libmvec'ini kullanır: o makinede derlenip çalıştırılan WRF ile uyuşur, ama Intel'de yapılmış
  referanslarla uyuşmaz.
- **`CPPWRF_LIBMVEC_VENDOR`** (`intel` varsayılan ya da `amd`): taşınabilir işlevlerin hangi üreticinin yaklaşık ters
  sonuçlarını kullanacağını seçer; CPU'da ve GPU'da geçerlidir. AMD Zen 3, Zen 4 ve Zen 5 bir tabloyu, denenen Intel
  kuşakları (Comet Lake, Emerald Rapids, Granite Rapids) bir başka tabloyu paylaşır; daha eski kuşaklar denenmedi.
  CPU vakalarının sonuçları [AMD libmvec kipi](../STATUS.md#amd-mode-cppwrf_libmvec_vendoramd) bölümündedir. CUDA'da
  tabloların denetimi iki kipi de kapsar; AMD tablolarıyla tüm model CUDA FP64 koşuları doğrulanmadı.
  `CPPWRF_PORTABLE_LIBMVEC=OFF` yalnızca CPU'nun FP64 `log` / `log10` işlevlerini değiştirir (FP32 `powf`, GPU ve
  `ctest -L diff` seçilen üreticinin tablolarını kullanmaya devam eder); bu yüzden `OFF`'u yalnızca seçilen
  üreticinin bir işlemcisinde kullanın (CMake uyarır).
- **`CPPWRF_CUDA_GLIBC_MATH`** (yalnız CUDA FP64; `ON` varsayılan): `ON`, CUDA'nın matematik kitaplığı yerine
  glibc'nin `exp`, `log`, `pow` ve diğer işlevlerinin GPU'ya taşınmış hâllerini çalıştırır. Doğrulanmış FP64
  karşılaştırmaları bu ayarla yapılır ([STATUS.md](../STATUS.md)). `OFF`, CUDA'nın matematik kitaplığını kullanır ve
  WRF ile yalnızca yuvarlama hatası düzeyinde uyuşur.
- **`CPPWRF_CUDA_FP32_IDENTITY`:** `ON` (varsayılan) FP32 GPU derlemesinde her çekirdekte FMA birleştirmesini kapatır
  ve glibc 2.41'in float işlevlerini GPU'da çalıştırır; böylece `gpu-fp32`, `cpu-fp32` ile bit bit özdeş sonuç verir.
  `OFF` isteğe bağlı hızlı kiptir (FMA birleştirmesi ve CUDA'nın matematik kitaplığı; [FP32_ACCURACY.md](../FP32_ACCURACY.md)).

x86-64 FP32 derlemeleri float işlevleri için sistemin libm'ini çağırmaz: glibc 2.41'in işlevleri programın içindedir
(tek argümanlılar her float girdide, `powf` ve `atan2f` 2^32 argüman çiftinde ve özel değerlerde glibc 2.41 ile aynı
çıktığı denetlenmiş hâlleriyle). Bu yüzden `cpu-fp32`, [FP32_IDENTITY.md](../FP32_IDENTITY.md)'deki doğrulanmış
vakalarda başka glibc sürümlerinde de WRF real*4'ün bitlerini verir (Ubuntu 24.04'te, glibc 2.39 ile derlenmiş ikili
dosyalarla denendi).

CMake, `-ffp-contract=off` bayrağını ve nvcc'nin `--fmad=false` bayrağını (FP64 ve varsayılan FP32) kendisi ekler;
sonucu değiştiren bayrakları ise derlenebilen her yapılandırmanın bayraklarında (`CMAKE_<LANG>_FLAGS_<CONFIG>`
dahil) reddeder:

- **CPU:** `-ffast-math`, `-Ofast`, `-ffp-contract=fast` ve x87 aritmetiği (`-mfpmath=387`, `-m32`,
  `-fexcess-precision=fast`; derlemeler SSE2 x86-64 ya da aarch64 içindir).
- **GPU:** `--use_fast_math`, `-ftz=true`, `-prec-div=false`, `-prec-sqrt=false` ve FP64 ile FP32 özdeşlik
  derlemelerinde `--fmad=true`.

Her birinin açıklaması: [USER_GUIDE.md](../USER_GUIDE.md#required-flags-and-determinism).

## Kurulum

```bash
cmake --install build-cpu --prefix "$HOME/cppwrf"     # build-gpu-dp ve build-gpu de aynı dizine kurulabilir
export PATH="$HOME/cppwrf/bin:$PATH"
```

Kurulan dosyalar:

| Yol | İçerik |
|---|---|
| `bin/cppwrf-<tür>` | Kurulan her derleme türünün modeli. `bin/cppwrf`, en son kurulana bağlantıdır. |
| `bin/cppwrf_real` | real.exe'nin yerine geçen program (`cppwrf-realexe` çağırır) |
| `bin/cppwrf-run`, `bin/cppwrf-wrf`, `bin/cppwrf-realexe`, `bin/cppwrf-check`, `bin/cppwrf-compare`, `bin/cppwrf-bench`, `bin/cppwrf-fit`, `bin/cppwrf-post`, `bin/cppwrf-verify-obs` | Kullanıcı araçları |
| `share/cppwrf/data` | Programların okuduğu RRTMG tabloları ve WRF G/Ç şeması |
| `share/cppwrf/tools`, `share/cppwrf/python`, `share/cppwrf/verify` | Namelist çeviricisi, `cppwrf` Python paketi, karşılaştırma kodu |
| `share/cppwrf/configs`, `share/cppwrf/examples` | Örnek yapılandırmalar, hızlı başlangıç ve öz denetim |
| `share/doc/cppwrf` | Belgeler ve lisanslar |

Kurulan programlar verilerini kendi konumlarından (`bin/../share/cppwrf/data`) bulur, yani kaynak ağacı silinebilir.
Başka bir yer göstermek için `CPPWRF_DATA_DIR` ortam değişkenini kullanın. Kurulmamış bir derleme ağacı `data/`
dizinini derlendiği kaynak ağacından okur.

Python paketi pip ile de kurulabilir (`pip install ./python`, bkz. [PYTHON.md](../PYTHON.md)). pip olmadan
`PYTHONPATH=$HOME/cppwrf/share/cppwrf/python` ayarlayın.

Gerçek veri koşuları için fizik tablolarını (`LANDUSE.TBL`, `VEGPARM.TBL`, `RRTM_DATA`, ...) WRF v4.8.0'ın `run/`
dizininden vaka dizinine kopyalayın ya da bağlayın; WRF'yi derlemeniz gerekmez. Derlenmemiş bir WRF kaynak ağacında
`NoahmpTable.TBL` gibi Noah-MP parametrelerini gerektiğinde `phys/noahmp/parameters/` dizininden alın.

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

- **Sürüm paketleri.** Her derleme türü için bir `.tar.gz` vardır, ör. `cppwrf-1.7.0-cpu-fp64-linux-x86_64.tar.gz` ve
  `cppwrf-1.7.0-gpu-fp32-sm80-86-89-90-120-linux-x86_64.tar.gz`. Herhangi bir yere açıp `bin/` dizinini kullanmanız
  yeterlidir. İkili dosyalar Debian 13'te taşınabilir biçimde (`CPPWRF_NATIVE=OFF`) derlenir ve şunları ister:
  - glibc 2.38 ya da üstü ve GCC 13.2 ya da üstünün libstdc++'ı (`GLIBCXX_3.4.32`); Debian 13 ve Ubuntu 24.04'te
    ikisi de vardır;
  - Debian 13'ün NetCDF ve HDF5 kitaplıkları (`libnetcdf.so.22`, `libhdf5_serial.so.310`: `apt install libnetcdf22`)
    ve `libgomp1`; başka NetCDF sürümleri olan dağıtımlarda kaynaktan derleyin ya da kapsayıcı kullanın;
  - GPU paketleri için: derlemenin CUDA sürümüne uygun bir NVIDIA sürücüsü (CUDA 12.8 için 570 ya da üstü, CUDA
    13.0 için 580 ya da üstü), CUDA çalışma kitaplığı `libcudart.so.<ana sürüm>` ve dosya adındaki mimarilerden
    birinde bir GPU.
- **Kapsayıcılar.** Hazır imgeler (`ghcr.io/xassemblianist/cppwrf:latest-cpu` ve `:latest-cuda`) ve tek komutluk
  tahmin için bkz. [Docker ile tek komut](HIZLI_BASLANGIC.md#docker-ile-tek-komut). Yerelde derlemek için
  `packaging/` altındaki tarifleri kullanın:

  ```bash
  docker build -f packaging/docker/Dockerfile.cpu -t cppwrf:cpu .        # Debian 13: cpu-fp64, cpu-fp32
  docker build -f packaging/docker/Dockerfile.cuda -t cppwrf:cuda .      # Ubuntu 24.04 üzerinde CUDA 13.0: gpu-fp32, gpu-fp64, cpu-fp64
  docker run --rm --gpus all -u "$(id -u):$(id -g)" -v "$PWD/vaka:/work" cppwrf:cuda   # cppwrf-run: met_em ya da wrfinput -> wrfout

  apptainer build cppwrf-cuda.sif packaging/apptainer/cppwrf-cuda.def
  cd vaka && apptainer run --nv ../cppwrf-cuda.sif --mode gpu-fp64
  ```

  CUDA imgesi Ubuntu 24.04'tür (glibc 2.39). Bit bit özdeşliğin WRF referansları Debian 13'te (glibc 2.41) yapıldı
  ve FP64 derlemelerinin ana makine kodu glibc'nin libm'ini çağırır: bu imgede WRF ile bit bit özdeşliğe güvenmeden
  önce `gpu-fp64` sonuçlarını `cpu-fp64` ile `cppwrf-compare` kullanarak karşılaştırın. x86-64 FP32 derlemeleri
  glibc 2.41'in float işlevlerini içinde taşır; sonuçları imgenin libm'ine bağlı değildir. `packaging/spack`
  altında denenmemiş bir Spack tarifi de vardır (`spack repo add packaging/spack`, ardından
  `spack install cppwrf +cuda cuda_arch=89 precision=single`).

## Sık karşılaşılan sorunlar

| Belirti | Neden ve çözüm |
|---|---|
| `cppwrf_real` yok ya da gerçek veri koşusu NetCDF gerektiğini söylüyor | CMake NetCDF desteği olmadan yapılandırılmış: `libnetcdf-dev` kurup yeniden yapılandırın. NetCDF başka bir önek dizindeyse `-DCMAKE_PREFIX_PATH=/o/dizin` verin. |
| `'-ffast-math' changes the floating-point results` | Bayrağı kaldırın; ortamdaki `CXXFLAGS` değişkenine de bakın. CPPWRF sonucu değiştiren bayrakları reddeder. |
| `nvcc fatal: Unsupported gpu architecture 'compute_120'` | CUDA 12.8'den eski: `CMAKE_CUDA_ARCHITECTURES` listesinden 120'yi çıkarın. |
| `unsupported GNU version` | nvcc varsayılan g++'yı kabul etmiyor: `-DCMAKE_CUDA_HOST_COMPILER=g++-13` verin ya da daha yeni bir CUDA kurun. |
| `CMAKE_CUDA_ARCHITECTURES ... native ... no GPU detected` | GPU'su olmayan bir makinede derleniyor: mimarileri listeleyin, ör. `-DCMAKE_CUDA_ARCHITECTURES=89`. |
| nvcc sonlandırılıyor ya da `virtual memory exhausted` | Daha az paralel iş kullanın: `cmake --build build-gpu -j 2`. |
| `libnetcdf.so.22` yüklenemiyor | Sürüm paketi başka bir NetCDF'li sistemde: kaynaktan derleyin ya da kapsayıcı kullanın. |
| `libcudart.so.12` ya da `.13` yüklenemiyor | Derlemenin CUDA ana sürümünün çalışma kitaplığını kurun ya da araç takımının `lib64` dizinini `LD_LIBRARY_PATH`'e ekleyin. |
| `CUDA driver version is insufficient for CUDA runtime version` | NVIDIA sürücüsünü güncelleyin ya da daha eski bir CUDA ile yapılmış derlemeyi kullanın. |
| `cannot open .../wrf_schema/wrf-4.8.0.tsv` ya da `cannot find rrtmg_lw_tables.bin` | Program verilerini bulamıyor: kurulu programı `bin/` dizininden çalıştırın ya da `CPPWRF_DATA_DIR`'i `share/cppwrf/data` (veya kaynak ağacının `data`) dizinine ayarlayın. |
| `a cppwrf binary for mode gpu-fp64 was not found` | O derleme türü kurulu değil ya da `PATH`'te değil: kurun ya da programı `--exe` veya `CPPWRF_EXE` ile gösterin. |
| Öz denetim özeti farklı | Sonucu değiştiren bayraklarla, `CPPWRF_PORTABLE_LIBMVEC=OFF`, `CPPWRF_CUDA_GLIBC_MATH=OFF` ile ya da GNU dışı bir derleyiciyle derlenmiş. Varsayılanlarla yeniden derleyin; sürerse bildirin ([FAQ.md](../FAQ.md)). |
