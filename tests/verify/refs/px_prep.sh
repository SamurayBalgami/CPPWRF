# SPDX-License-Identifier: GPL-3.0-or-later
# wrfref prep for tests/verify/refs/px_refs.txt (run in /w/wrf_runs): base_PXMET = run_P4_r8's met_em files at 00 and
# 06 UTC with IMPERV and CANFRA (percent, as geogrid's NLCD fields) and FLAG_IMPERV = FLAG_CANFRA = 1, which real.exe
# requires with sf_surface_physics = 7 (module_initialize_real.F:230-238). The domain (Anatolia, MODIS 21 categories)
# is outside the NLCD coverage, where geogrid gives 0; synthetic values exercise the Pleim-Xiu code that reads them:
# IMPERV = 70 x the urban fraction (category 13), CANFRA = 80 x the forest fractions (categories 1-5), to 0.1 percent.
mkdir -p base_PXMET
for t in 00 06; do cp /w/data/wrf_runs/real/run_P4_r8/met_em.d01.2026-10-12_$t:00:00.nc base_PXMET/; done
python3 - base_PXMET/met_em.d01.* <<'PY'
import sys
import netCDF4
import numpy as np
for path in sys.argv[1:]:
    d = netCDF4.Dataset(path, "a")
    lu = np.asarray(d["LANDUSEF"][0], dtype=np.float64)
    ref = d["LANDMASK"]
    for name, val, desc in (("IMPERV", np.round(70.0 * lu[12] * 10.0) / 10.0, "percent impervious surface (synthetic)"),
                            ("CANFRA", np.round(80.0 * lu[0:5].sum(axis=0) * 10.0) / 10.0,
                             "percent tree canopy (synthetic)")):
        v = d.createVariable(name, "f4", ref.dimensions)
        for a in ("FieldType", "MemoryOrder", "stagger", "sr_x", "sr_y"):
            v.setncattr(a, ref.getncattr(a))
        v.setncattr("units", "percent")
        v.setncattr("description", desc)
        v[0] = val.astype(np.float32)
        d.setncattr("FLAG_" + name, np.int32(1))
    d.close()
    print(path, "IMPERV / CANFRA added")
PY
