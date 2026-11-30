#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""WRF namelist.input to CPPWRF configuration (.ini) translator.

Converts WRF namelist.input into CPPWRF-compatible INI configuration files.
Implements a pure Python (f90nml-free) Fortran namelist parser.
Supports single-domain and nested multi-domain (max_dom > 1) execution.
Categorizes and warns/errors on unsupported or non-standard WRF options.

"""

import argparse
import datetime
import math
import os
import re
import sys
from typing import Any, Dict, List, Optional, Set, Tuple

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from wrf_max_domains import MAX_DOMAINS_DEFAULTS  # noqa: E402
from wrf_namelist_options import WRF_NAMELIST_OPTIONS  # noqa: E402


def _registry_defaults() -> Dict[str, Tuple[str, Any, str]]:
    """option -> (namelist group, Registry default, entries) of the EM Registry (data/wrf_schema, the RCONFIG rows
    of tools/wrf_schema/gen_wrf_schema.py); entries 1 or max_domains."""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "wrf_schema", "wrf-4.8.0.tsv")
    out = {}
    with open(path) as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            if t[0] != "RCONFIG" or len(t) < 6 or t[3] == "derived":
                continue
            typ, dv = t[2], t[4]
            if typ == "logical":
                v: Any = dv.lower() in (".true.", "t", ".t.")
            elif typ == "character":
                v = dv.strip('"')
            else:
                try:
                    v = int(dv) if typ == "integer" else float(re.sub("[dD]", "e", dv))
                except ValueError:  # array defaults such as (/173.15,.../)
                    v = dv
            out[t[1]] = (t[3], v, t[5])
    return out


REGISTRY_DEFAULTS = _registry_defaults()


# -----------------------------------------------------------------------------
# Verification tiers (data/option_tiers.txt; the model reads the same table, src/io/option_tiers.cpp)
# -----------------------------------------------------------------------------

TIERS = ("column_verified", "unverified")  # below "verified"; an option value without a row is verified


def parse_option_tiers(text: str, source: str) -> List[Dict[str, Any]]:
    """The rows of a tier table: config_key, wrf_group, wrf_key (None for '-'), values, tier, note (the format is in
    data/option_tiers.txt; src/io/option_tiers.cpp parses it the same way)."""
    rows = []
    for n, line in enumerate(text.splitlines(), 1):
        line = line.split("#", 1)[0]
        parts = line.split(None, 4)
        if not parts:
            continue
        where = f"{source}:{n}"
        if len(parts) < 4:
            raise ValueError(f"{where}: a row is <config key> <wrf group.key> <values> <tier> [note]")
        ckey, wrf, vals, tier = parts[:4]
        group = key = None
        if wrf != "-":
            group, dot, key = wrf.lower().partition(".")
            if not dot or not group or not key:
                raise ValueError(f"{where}: the WRF option '{wrf}' is not <group>.<key> (or -)")
        if tier not in TIERS:
            raise ValueError(f"{where}: tier '{tier}' is not column_verified or unverified")
        items = [v.strip().lower() for v in vals.split(",")]
        for it in items:
            if not it:
                raise ValueError(f"{where}: empty value")
            if ":" in it:
                lo, hi = (_tier_number(x) for x in it.split(":", 1))
                if lo is None or hi is None or lo > hi:
                    raise ValueError(f"{where}: value range '{it}' is not lo:hi")
        rows.append({"config_key": None if ckey == "-" else ckey, "wrf_group": group, "wrf_key": key,
                     "values": items, "tier": tier, "note": parts[4].strip() if len(parts) > 4 else ""})
    return rows


def _tier_number(s: str) -> Optional[float]:
    try:
        return float(s.strip().lower().replace("d", "e"))
    except ValueError:
        return None


_TRUE = ("true", ".true.", "t", ".t.", "yes", "1")
_FALSE = ("false", ".false.", "f", ".f.", "no", "0")


def tier_value_matches(items: List[str], value: Any) -> bool:
    """A namelist value against a row's values (integers, numbers, lo:hi, true / false, words, *)."""
    if isinstance(value, bool):
        v = "true" if value else "false"
    else:
        v = str(value).strip()
        if len(v) >= 2 and v[0] in "'\"" and v[-1] == v[0]:
            v = v[1:-1].strip()
        v = v.lower()
    vn = None if isinstance(value, bool) else _tier_number(v)
    vb = True if v in _TRUE else False if v in _FALSE else None
    for it in items:
        if it == "*":
            return True
        if ":" in it:
            lo, hi = (_tier_number(x) for x in it.split(":", 1))
            if vn is not None and lo <= vn <= hi:
                return True
        elif _tier_number(it) is not None:
            if vn is not None and vn == _tier_number(it):
                return True
        elif it in _TRUE or it in _FALSE:
            if vb is not None and vb == (it in _TRUE):
                return True
        elif v == it:
            return True
    return False


def _load_option_tiers() -> List[Dict[str, Any]]:
    """data/option_tiers.txt, plus the file of $CPPWRF_OPTION_TIERS_EXTRA (as the model)."""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "option_tiers.txt")
    rows = []
    if os.path.exists(path):
        with open(path) as f:
            rows = parse_option_tiers(f.read(), "data/option_tiers.txt")
    extra = os.environ.get("CPPWRF_OPTION_TIERS_EXTRA")
    if extra:
        with open(extra) as f:
            rows += parse_option_tiers(f.read(), extra)
    return rows


OPTION_TIERS = _load_option_tiers()


def wrf_get_fieldstr(ix: int, c: str, instr: str, noutstr: int) -> Tuple[bool, str]:
    """frame/module_domain.F get_fieldstr: field ix (1-based) of instr between separators c; a separator search starts
    two characters after the previous separator (an empty field swallows the next separator). (False, "") when there is
    no such field or it is longer than noutstr + 1 characters (as src/wrf_io/wrf_schema.cpp)."""
    n = len(instr.rstrip(" "))  # LEN(TRIM(instr))
    dexes, prev = [1], 1
    while len(dexes) < 1000:  # MAX_DEXES
        p = instr.find(c, prev - 1) if prev <= n else -1
        if 0 <= p < n:
            dexes.append(p + 2)
            prev = dexes[-1] + 1
        else:
            dexes.append(n + 2)
    if ix < 1 or ix >= len(dexes):
        return False, ""
    a, b = dexes[ix - 1], dexes[ix]
    if (b - 2) - a > noutstr or a == b:
        return False, ""
    return True, instr[a - 1:b - 2] if b - 1 > a else ""


# -----------------------------------------------------------------------------
# Fortran Namelist Tokenizer and Parser (f90nml-free)
# -----------------------------------------------------------------------------


class NamelistParseError(Exception):
    """Raised when namelist parsing fails."""
    pass


def _tokenize(text: str) -> List[Tuple[str, str, int]]:
    """Tokenize Fortran namelist text.
    
    Returns a list of (token_type, token_value, line_number) tuples.
    Token types:
      - 'GROUP_START': '&' followed by group name
      - 'GROUP_END': '/' or '&end'
      - 'EQUALS': '='
      - 'COMMA': ','
      - 'VALUE': unquoted literal or quoted string
    """
    tokens = []
    lines = text.splitlines()
    
    for line_idx, line in enumerate(lines, 1):
        i = 0
        n = len(line)
        while i < n:
            c = line[i]
            
            # Whitespace
            if c.isspace():
                i += 1
                continue
                
            # Comment: '!' to end of line
            if c == '!':
                break
                
            # Group start: &name
            if c == '&':
                match = re.match(r'&([A-Za-z0-9_]+)', line[i:])
                if match:
                    gname = match.group(1)
                    if gname.lower() == 'end':
                        tokens.append(('GROUP_END', '&end', line_idx))
                    else:
                        tokens.append(('GROUP_START', gname.lower(), line_idx))
                    i += match.end()
                    continue
                else:
                    raise NamelistParseError(f"Line {line_idx}: invalid group syntax near '{line[i:]}'")
                    
            # Group end: '/'
            if c == '/':
                tokens.append(('GROUP_END', '/', line_idx))
                i += 1
                continue
                
            # Equals: '='
            if c == '=':
                tokens.append(('EQUALS', '=', line_idx))
                i += 1
                continue
                
            # Comma: ','
            if c == ',':
                tokens.append(('COMMA', ',', line_idx))
                i += 1
                continue
                
            # Quoted string ('...' or "...")
            if c in ("'", '"'):
                quote = c
                start = i
                i += 1
                s_chars = []
                while i < n:
                    if line[i] == quote:
                        if i + 1 < n and line[i + 1] == quote:
                            # Escaped quote: '' or ""
                            s_chars.append(quote)
                            i += 2
                        else:
                            i += 1
                            break
                    else:
                        s_chars.append(line[i])
                        i += 1
                else:
                    raise NamelistParseError(f"Line {line_idx}: unterminated string literal starting with {quote}")
                tokens.append(('VALUE', ''.join(s_chars), line_idx))
                continue
                
            # Word / Number / Expression / Identifier
            start = i
            while i < n and not line[i].isspace() and line[i] not in (',', '=', '/', '!', '&'):
                i += 1
            raw_val = line[start:i]
            tokens.append(('VALUE', raw_val, line_idx))
            
    return tokens


def _parse_scalar_value(s: str) -> Any:
    """Parse a single token string into a Python bool, int, float, or str."""
    low = s.strip().lower()
    
    # Booleans
    if low in ('.true.', '.t.', 't'):
        return True
    if low in ('.false.', '.f.', 'f'):
        return False
        
    # Integers
    if re.fullmatch(r'[+-]?\d+', low):
        try:
            return int(low)
        except ValueError:
            pass
            
    # Floats (including Fortran exponents d/D and trailing dots like 5000.)
    f_str = re.sub(r'[dD]', 'e', low)
    if re.fullmatch(r'[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?', f_str):
        try:
            return float(f_str)
        except ValueError:
            pass
            
    # Fallback to string as-is (a quoted value keeps its leading blanks, as WRF's namelist read)
    return s.rstrip(" ")


_NULL = object()  # a null value of list-directed input (",," or "3*"): the element keeps its value


def parse_namelist(text: str) -> Dict[str, Dict[str, List[Any]]]:
    """Parse namelist text into a dictionary of groups and key -> list of values.

    Structure: { 'group_name': { 'key_name': [val1, val2, ...] } }
    Keys and group names are normalized to lowercase.
    As gfortran's namelist read in WRF (config_reads.inc: REWIND, then one READ per group): only the first
    occurrence of a group is read; key(i) = ... assigns from element i; a repeated key assigns again from its
    first element; null values (",," and "n*") and elements before key(i) that nothing assigns are None (the
    translator gives a max_domains option its Registry default there). Handles 3*0 -> [0, 0, 0].
    """
    tokens = _tokenize(text)
    data: Dict[str, Dict[str, List[Any]]] = {}
    current_group: Optional[str] = None
    seen_groups: Set[str] = set()

    idx = 0
    num_tokens = len(tokens)

    while idx < num_tokens:
        tok_type, tok_val, line_num = tokens[idx]

        if tok_type == 'GROUP_START':
            # a group that appears again is not read (WRF rewinds and reads the first one)
            current_group = None if tok_val in seen_groups else tok_val
            seen_groups.add(tok_val)
            if current_group is not None:
                data[current_group] = {}
            idx += 1
            continue

        elif tok_type == 'GROUP_END':
            current_group = None
            idx += 1
            continue

        elif tok_type == 'VALUE':
            if current_group is None:
                idx += 1
                continue

            key = tok_val.lower()
            start = 0
            m = re.fullmatch(r'(\w+)\(\s*(\d+)\s*\)', key)
            if m:
                key, start = m.group(1), int(m.group(2)) - 1
            elif '(' in key:
                raise NamelistParseError(f"Line {line_num}: unsupported array section '{tok_val}'")

            idx += 1
            if idx >= num_tokens:
                break

            next_type, next_val, _ = tokens[idx]
            if next_type != 'EQUALS':
                continue
            idx += 1  # Skip '='

            values: List[Any] = []
            after_sep = True  # after '=' or a comma: another comma is a null value
            last_value_idx = None
            while idx < num_tokens:
                t_type, t_val, _ = tokens[idx]
                if t_type == 'GROUP_END' or t_type == 'GROUP_START':
                    break
                if t_type == 'EQUALS':
                    if last_value_idx is not None:  # that value was the name of the next option
                        values.pop()
                        idx = last_value_idx
                    break
                if t_type == 'COMMA':
                    if after_sep:
                        values.append(_NULL)
                    after_sep = True
                    idx += 1
                    continue
                if t_type == 'VALUE':
                    repeat_match = re.fullmatch(r'(\d+)\*(.*)', t_val)
                    if repeat_match:
                        count = int(repeat_match.group(1))
                        val_str = repeat_match.group(2)
                        parsed_val = _NULL if val_str == '' else _parse_scalar_value(val_str)
                        values.extend([parsed_val] * count)
                    else:
                        values.append(_parse_scalar_value(t_val))
                    last_value_idx = idx
                    after_sep = False
                    idx += 1

            reg = REGISTRY_DEFAULTS.get(key)
            logical = reg is not None and reg[0] == current_group and isinstance(reg[1], bool)
            cur = data[current_group].setdefault(key, [])
            for n, v in enumerate(values):
                while len(cur) <= start + n:
                    cur.append(None)
                if logical and v is not _NULL and v is not None and not isinstance(v, bool):
                    # gfortran's logical input: an optional '.', then T or F; the rest of the word is skipped
                    lm = re.match(r'\.?([tf])', v.lower()) if isinstance(v, str) else None
                    if not lm:
                        raise NamelistParseError(f"Line {line_num}: bad logical value '{v}' for {key}")
                    v = lm.group(1) == 't'
                if v is not _NULL:
                    cur[start + n] = v
            while cur and cur[-1] is None:
                cur.pop()
            if not cur:
                del data[current_group][key]

        else:
            idx += 1

    return data


# -----------------------------------------------------------------------------
# Options Mapping Specification & Validation
# -----------------------------------------------------------------------------

# physics options a nest may set differently from its parent (verified bit-identical with WRF nests)
PER_DOMAIN_PHYS = {"cu_physics", "cudt", "radt", "bldt", "cu_rad_feedback", "bmj_rad_feedback", "prec_acc_dt"}  # max_domains entries of the WRF Registry
SUPPORTED_OPTIONS = {
    "mp_physics": {
        0: "None / off",
        1: "Kessler warm-rain",
        2: "Purdue Lin",
        3: "WSM3 3-class simple ice",
        4: "WSM5 5-class single-moment",
        5: "Ferrier-Aligo (FER_MP_HIRES; one domain, FP64 only)",
        6: "WSM6 6-class single-moment",
        7: "Goddard 4-ice (NUWRF4ICESCHEME; one domain, RRTMG, FP64 only)",
        8: "Thompson",
        10: "Morrison two-moment (morr_rimed_ice 0 / 1, constant droplet number: progn = 0)",
        14: "WDM5 5-class double-moment warm rain (ccn_conc)",
        16: "WDM6 6-class double-moment warm rain (hail_opt 0 / 1, ccn_conc)",
        28: "Thompson aerosol-aware (aer_init_opt = 0, wif_input_opt 0 / 1)",
        17: "NSSL 2-moment with hail (as mp_physics = 18 with its defaults)",
        18: "NSSL 2-moment with hail, CCN and graupel / hail volume (WRF's defaults of the nssl_* options)",
        50: "P3, one ice category, constant droplet number",
        51: "P3, one ice category, predicted droplet number",
    },
    "sf_sfclay_physics": {
        0: "None / off",
        1: "Revised MM5 surface layer (sfclayrev)",
        2: "Eta similarity surface layer (MYJ)",
        4: "QNSE surface layer (with the QNSE PBL)",
        5: "MYNN surface layer",
        7: "Pleim-Xiu surface layer (with the ACM2 PBL and Noah or the Pleim-Xiu LSM)",
    },
    "sf_surface_physics": {
        0: "None / off",
        1: "5-layer thermal diffusion land surface (slab)",
        2: "Unified Noah land surface model (4 soil layers)",
        3: "RUC land surface model (6 or 9 soil levels)",
        4: "Noah-MP land surface model (v5.1.2, 4 soil layers)",
        7: "Pleim-Xiu land surface model (2 soil layers; with the Pleim-Xiu surface layer and ACM2, no soil nudging)",
    },
    "bl_pbl_physics": {
        0: "None / off",
        1: "YSU (Yonsei University) planetary boundary layer",
        2: "MYJ (Mellor-Yamada-Janjic) planetary boundary layer",
        4: "QNSE (quasi-normal scale elimination) planetary boundary layer (mfshconv 0, 1)",
        5: "MYNN-EDMF planetary boundary layer",
        7: "ACM2 (Asymmetric Convective Model 2) planetary boundary layer",
        8: "BouLac (Bougeault-Lacarrere) TKE planetary boundary layer (without BEP urban)",
    },
    "cu_physics": {
        0: "None / off",
        1: "Kain-Fritsch cumulus parameterization",
        2: "Betts-Miller-Janjic cumulus parameterization",
        3: "Grell-Freitas cumulus parameterization",
        5: "Grell 3D ensemble cumulus parameterization",
        6: "Tiedtke cumulus parameterization",
        11: "Multi-scale Kain-Fritsch cumulus parameterization",
        16: "New Tiedtke cumulus parameterization",
    },
    "ra_lw_physics": {
        0: "None / off",
        1: "RRTM longwave radiation",
        4: "RRTMG longwave radiation",
    },
    "ra_sw_physics": {
        0: "None / off",
        1: "Dudhia shortwave radiation",
        4: "RRTMG shortwave radiation",
    },
    "diff_opt": {
        0: "None / off",
        1: "Cartesian or coordinate-surface diffusion",
        2: "Physical-space (full metric) diffusion",
    },
    "km_opt": {
        1: "Constant eddy viscosity (khdif / kvdif)",
        2: "1.5-order prognostic TKE",
        3: "3D Smagorinsky",
        4: "2D horizontal Smagorinsky",
    },
    "damp_opt": {
        0: "None / off",
        1: "Upper diffusive damping layer",
        2: "Rayleigh relaxation layer",
        3: "Implicit Rayleigh damping of w in upper layer",
    },
    "h_adv_order": {5: "5th-order upwind", 6: "6th-order centered"},
    "v_adv_order": {3: "3rd-order upwind", 4: "4th-order centered"},
}

# share/module_check_a_mundo.F setup_physics_suite: the -1 options of each suite
PHYSICS_SUITES = {
    "conus": {"mp_physics": 8, "cu_physics": 6, "ra_lw_physics": 4, "ra_sw_physics": 4,
              "bl_pbl_physics": 2, "sf_sfclay_physics": 2, "sf_surface_physics": 2},
    "tropical": {"mp_physics": 6, "cu_physics": 16, "ra_lw_physics": 4, "ra_sw_physics": 4,
                 "bl_pbl_physics": 1, "sf_sfclay_physics": 1, "sf_surface_physics": 2},
}

# WRF 4.8.0 Noah-MP v5.1.2 option values ported (the others are errors, as in the model's validate_noahmp_options):
# opt_runsrf / opt_runsub 5 (MMF groundwater input) and 8 (dynamic VIC: WRF reads an uninitialised local), opt_infdv
# (dynamic VIC only), opt_alb 3 (SNICAR), opt_soil 2-4 / opt_pedo, opt_crop, opt_irr / opt_irrm, opt_tdrn and
# opt_wetland 2 (input fields) are not ported
SUPPORTED_NOAHMP_OPTIONS = {
    "dveg": (1, 2, 3, 4, 5, 6, 7, 8, 9),
    "opt_crs": (1, 2),
    "opt_btr": (1, 2, 3),
    "opt_runsrf": (1, 2, 3, 4, 6, 7),
    "opt_runsub": (1, 2, 3, 4, 6, 7),
    "opt_sfc": (1, 2),
    "opt_frz": (1, 2),
    "opt_inf": (1, 2),
    "opt_rad": (1, 2, 3),
    "opt_alb": (1, 2),
    "opt_snf": (1, 2, 3, 4, 5),
    "opt_tbot": (1, 2),
    "opt_stc": (1, 2, 3),
    "opt_gla": (1, 2),
    "opt_rsf": (1, 2, 3, 4),
    "opt_soil": (1,),
    "opt_pedo": (1,),
    "opt_crop": (0,),
    "opt_irr": (0,),
    "opt_irrm": (0,),
    "opt_infdv": (0,),
    "opt_tdrn": (0,),
    "opt_tksno": (1, 2, 3, 4, 5),
    "opt_compact": (1, 2),
    "opt_scf": (1, 2),
    "opt_wetland": (0, 1),
}

# &dynamics options that WRF applies but CPPWRF does not port: any non-default value is an error
UNSUPPORTED_DYNAMICS_SWITCHES = {
    "diff_6th_slopeopt": "6th-order diffusion slope limiter",
    "sfs_opt": "nonlinear backscatter / anisotropy (NBA) subfilter stresses",
    "m_opt": "subfilter stress output",
    "tracer_mix2_off": "tracer 2nd-order diffusion switch",
    "tracer_mix6_off": "tracer 6th-order diffusion switch",
    "chem_mix2_off": "chemistry 2nd-order diffusion switch",
    "chem_mix6_off": "chemistry 6th-order diffusion switch",
    "zadvect_implicit": "implicit-explicit vertical advection (IEVA)",
    "pert_coriolis": "perturbation Coriolis",
    "tracer_opt": "passive tracers",
}

# moist_adv_opt / scalar_adv_opt / tke_adv_opt values CPPWRF ports (WRF: 0 original, 1 positive definite,
# 2 monotonic, 3 WENO, 4 positive-definite WENO; module_em.F rk_scalar_tend)
ADV_OPTS = (0, 1, 2, 3, 4)
ADV_OPTS_TEXT = ("CPPWRF supports 0 (simple), 1 (positive-definite), 2 (monotonic), 3 (WENO) and 4 "
                 "(positive-definite WENO).")

# dynamics options whose value must stay at the WRF default (other values are not ported)
DEFAULT_ONLY_OPTIONS = {
    ("dynamics", "phi_adv_z"): (1, "geopotential advection without double-staggered omega"),
    ("physics", "no_mp_heating"): (0, "microphysics without latent heating"),
    ("physics", "mp_zero_out"): (0, "microphysics zero-out of small moist values"),
    ("bdy_control", "polar"): (False, "polar filters and boundaries"),
    ("bdy_control", "have_bcs_moist"): (False, "moist species from the boundary file"),
    ("bdy_control", "have_bcs_scalar"): (False, "scalar species from the boundary file"),
    ("dynamics", "use_baseparam_fr_nml"): (False, "base-state parameters from the namelist"),
    ("dynamics", "use_input_w"): (False, "vertical velocity from the input file"),
    ("domains", "rebalance"): (0, "rebalancing of the input state"),
    ("time_control", "cycling"): (False, "cycling of the input state"),
    ("dfi_control", "dfi_opt"): (0, "digital filter initialisation"),
    ("domains", "grid_allowed"): (True, "domains that are not integrated (grid_allowed)"),
    ("dynamics", "use_q_diabatic"): (0, "qv / qc diabatic terms in the scalar tendencies (q_diabatic_add)"),
    ("dynamics", "rad_nudge"): (0, "theta relaxation to the initial profile (theta_relaxation)"),
    # history output options (fields or streams CPPWRF does not write)
    ("dynamics", "do_avgflx_em"): (0, "time-averaged mass fluxes in the history output (AVGFLX_*)"),
    ("dynamics", "do_avgflx_cugd"): (0, "time-averaged convective mass fluxes in the history output (AVGFLX_*)"),
    ("physics", "acc_phy_tend"): (0, "accumulated physics tendencies in the history output (ATHCUTEN, ...)"),
    # physics and surface options of WRF's drivers that CPPWRF does not port (they change results or the output)
    ("physics", "ua_phys"): (False, "UA Noah snow physics"),
    ("physics", "sf_surface_mosaic"): (0, "Noah mosaic land use"),
    ("physics", "mosaic_lu"): (0, "RUC LSM mosaic land use"),
    ("physics", "mosaic_soil"): (0, "RUC LSM mosaic soil"),
    ("physics", "sf_ocean_physics"): (0, "ocean mixed layer / 3-D ocean model"),
    ("physics", "omlcall"): (0, "ocean mixed layer"),
    ("physics", "aercu_opt"): (0, "aerosol-aware cumulus"),
    ("physics", "windfarm_opt"): (0, "wind farm parameterisation"),
    ("physics", "sf_surf_irr_scheme"): (0, "irrigation"),
    ("physics", "distributed_ahe_opt"): (0, "anthropogenic heat (AHE of the urban canopy model)"),
    ("physics", "kf_edrates"): (0, "KF entrainment / detrainment rate outputs (UDR_KF, DDR_KF, UER_KF, DER_KF, TIMEC_KF)"),
    ("physics", "ra_sw_eclipse"): (0, "solar eclipse in the shortwave radiation (ECOBSC, ECMASK)"),
    ("diags", "solar_diagnostics"): (0, "solar diagnostics (radiation_driver's Solar_step every step, SZA, CLRNIDX ...)"),
    ("fdda", "grid_sfdda"): (0, "surface grid nudging (needs wrfsfdda_d0N from OBSGRID)"),
    ("fire", "ifire"): (0, "wildland fire model"),
    ("stoch", "multi_perturb"): (0, "stochastic multi-physics perturbations"),
    ("stoch", "sppt"): (0, "stochastically perturbed physics tendencies"),
    ("stoch", "skebs"): (0, "stochastic kinetic-energy backscatter"),
    ("stoch", "rand_perturb"): (0, "random perturbations"),
    ("stoch", "spp"): (0, "stochastically perturbed parameters"),
    ("stoch", "spp_pbl"): (0, "stochastically perturbed PBL parameters"),
    ("stoch", "spp_conv"): (0, "stochastically perturbed convection parameters"),
    ("stoch", "spp_lsm"): (0, "stochastically perturbed land-surface parameters"),
    ("stoch", "perturb_bdy"): (0, "perturbed lateral boundary tendencies (spec_bdy_dry_perturb)"),
    ("stoch", "perturb_chem_bdy"): (0, "perturbed chemistry boundaries"),
    ("bdy_control", "constant_bc"): (False, "constant lateral boundaries (zero_bdytend)"),
    ("bdy_control", "multi_bdy_files"): (False, "one boundary file per interval"),
}

# max_domains options that are single values in CPPWRF: every domain must have domain 1's value
SAME_ON_ALL_DOMAINS = (("physics", "kim_tofd"), ("physics", "tofd_factor"))

UNSUPPORTED_PHYSICS_SWITCHES = {
    "shcu_physics": "Separate shallow cumulus scheme",
    "swint_opt": "Shortwave radiation interpolation between radt calls",
    "seaice_thickness_opt": "Variable sea-ice thickness option",
    "seaice_snowdepth_opt": "Sea-ice snow depth option",
    "seaice_albedo_opt": "Sea-ice albedo option",
    "ra_call_offset": "Radiation call offset",
    "shalwater_z0": "Shallow-water roughness formulation",
    "scm_force_flux": "Single-column model prescribed surface flux",
}
# the namelist group of a switch above other than &physics (Registry.EM_COMMON: scm_force_flux is &scm, one value)
UNSUPPORTED_SWITCH_GROUPS = {"scm_force_flux": "scm"}

IGNORED_WRF_OPTIONS = {
    # &time_control
    "frames_per_outfile": "Frame count per NetCDF file handled by output format",
    "debug_level": "WRF internal logging verbosity",
    "input_from_file": "Real case initialization always reads wrfinput",
    "iofields_filename": "Custom NetCDF field selection (handled by WrfHistory via output.wrf_namelist)",
    "use_netcdf_classic": "NetCDF classic format of the wrfout / wrfrst files (read by the model from the WRF namelist)",
    "io_form_restart": "No restart files (restart_interval = 0)",
    "start_year": "Start date component (every domain the same; a missing entry is the Registry default)",
    "start_month": "Start date component (every domain the same; a missing entry is the Registry default)",
    "start_day": "Start date component (every domain the same; a missing entry is the Registry default)",
    "start_hour": "Start date component (every domain the same; a missing entry is the Registry default)",
    "start_minute": "Start date component (every domain the same; a missing entry is the Registry default)",
    "start_second": "Start date component (every domain the same; a missing entry is the Registry default)",
    "end_year": "End date component (domain 1's run length without run_*; a nest must not end before domain 1)",
    "end_month": "End date component (domain 1's run length without run_*; a nest must not end before domain 1)",
    "end_day": "End date component (domain 1's run length without run_*; a nest must not end before domain 1)",
    "end_hour": "End date component (domain 1's run length without run_*; a nest must not end before domain 1)",
    "end_minute": "End date component (domain 1's run length without run_*; a nest must not end before domain 1)",
    "end_second": "End date component (domain 1's run length without run_*; a nest must not end before domain 1)",
    "interval_seconds": "Lateral boundary interval (read directly from wrfbdy_d01 NetCDF in real case)",
    # &domains
    "time_step_fract_num": "Combined into time.dt if non-zero",
    "time_step_fract_den": "Combined into time.dt if non-zero",
    "grid_id": "Domain grid hierarchy identifier",
    "parent_id": "Domain nesting parent identifier",
    "i_parent_start": "Domain nesting starting index",
    "j_parent_start": "Domain nesting starting index",
    "parent_grid_ratio": "Nesting grid refinement ratio",
    "parent_time_step_ratio": "Nesting timestep ratio",
    "feedback": "Two-way nesting feedback",
    "smooth_option": "Nesting boundary smoothing",
    "num_metgrid_levels": "Metgrid vertical levels used by real.exe",
    "num_metgrid_soil_levels": "Metgrid soil levels used by real.exe",
    "e_we": "Grid dimension (real case: checked against wrfinput as input_wrf does)",
    "e_sn": "Grid dimension (real case: checked against wrfinput as input_wrf does)",
    "e_vert": "Grid dimension (real case: checked against wrfinput as input_wrf does)",
    "s_we": "Domain starting index in X (always 1)",
    "s_sn": "Domain starting index in Y (always 1)",
    "s_vert": "Domain starting index in Z (always 1)",
    "p_top_requested": "Real case p_top read directly from wrfinput_d01",
    "dzbot": "real.exe vertical level generation (eta levels read from wrfinput_d01)",
    "dzstretch_s": "real.exe vertical level generation (eta levels read from wrfinput_d01)",
    "dzstretch_u": "real.exe vertical level generation (eta levels read from wrfinput_d01)",
    "num_land_cat": "Land-use category count (real case: checked against wrfinput as input_wrf does)",
    "io_form_auxinput4": "wrflowinp format (NetCDF); used with sst_update = 1",
    "auxinput4_inname": "wrflowinp file name; used with sst_update = 1",
    "auxinput4_interval": "wrflowinp interval; used with sst_update = 1",
    "dx": "Grid spacing (real case: the namelist value, checked against wrfinput as input_wrf does)",
    "dy": "Grid spacing (real case: the namelist value, checked against wrfinput as input_wrf does)",
    # &physics
    "ifsnow": "Snow effects flag (used by the slab LSM only)",
    "num_soil_layers": "Set from sf_surface_physics as check_a_mundo does: 4 (Noah, Noah-MP), 5 (slab), 6 or 9 (RUC), 2 (Pleim-Xiu)",
    # &dynamics
    "base_temp": "Base potential temperature (read from sounding or wrfinput)",
    "hybrid_opt": "Real case hybrid coordinate flag read directly from wrfinput_d01 global attribute",
    "h_sca_adv_order": "Scalar horizontal advection order (equal to h_mom_adv_order on every domain in CPPWRF)",
    "v_sca_adv_order": "Scalar vertical advection order (equal to v_mom_adv_order on every domain in CPPWRF)",
    "epssm": "Acoustic divergence damping parameter (default 0.1)",
    "smdiv": "Acoustic divergence damping parameter (default 0.1)",
    "emdiv": "External mode filter coefficient (default 0.01)",
    "diff_6th_factor": "Sixth-order diffusion factor (default 0.12; each domain's, used with its diff_6th_opt)",
    # &bdy_control
    "spec_bdy_width": "Real case lateral boundary width (must be 5; read from wrfbdy_d01)",
    "nested": "Child domain nested lateral boundary flag (handled automatically for [d02]..[d0N])",
    # &fdda, &grib2, &namelist_quilt
    "nio_tasks_per_group": "WRF quilt I/O server",
    "nio_groups": "WRF quilt I/O server",
}


# observation nudging (obs_nudge_opt = 1, phys/module_fddaobs_rtfdda.F): the &fdda options CPPWRF reads with WRF's
# Registry defaults, the max_domains ones (each domain's) and the single ones (domain 1's)
OBS_DOM_OPTIONS = (
    ("obs_nudge_wind", 0), ("obs_coef_wind", 0.0), ("obs_nudge_temp", 0), ("obs_coef_temp", 0.0),
    ("obs_nudge_mois", 0), ("obs_coef_mois", 0.0), ("obs_nudge_pstr", 0), ("obs_coef_pstr", 0.0),
    ("obs_rinxy", 0.0), ("obs_twindo", 0.0), ("obs_ionf", 1), ("obs_prt_freq", 1000),
    ("obs_no_pbl_nudge_uv", 0), ("obs_no_pbl_nudge_t", 0), ("obs_no_pbl_nudge_q", 0), ("fdda_end", 0.0),
)
OBS_ONE_OPTIONS = (
    ("max_obs", 0), ("obs_idynin", 0), ("obs_dtramp", 0.0), ("obs_sfc_scheme_horiz", 0), ("obs_sfc_scheme_vert", 0),
    ("obs_max_sndng_gap", 20.0), ("obs_sfcfact", 1.0), ("obs_sfcfacr", 1.0), ("obs_dpsmx", 7.5),
    *[(f"obs_nudgez{w}r{r}_{v}", -5000.0 if (w, r) == ("full", 4) else 50.0)
      for v in ("uv", "t", "q") for r in (1, 2, 4) for w in ("full", "ramp")],
    ("obs_nudgezfullmin", 50.0), ("obs_nudgezrampmin", 50.0), ("obs_nudgezmax", 3000.0),
    ("obs_scl_neg_qv_innov", 0),
)

# WRF options that are not translated and need not be: wrf.exe does not use them, or only in configurations
# CPPWRF rejects anyway (any other WRF option away from its Registry default is an error)
NO_EFFECT_OPTIONS = {
    # not used by wrf.exe 4.8.0 (Registry entries only; variants r32cor / r32curv identical to WRF)
    "do_coriolis": "not used by wrf.exe", "do_curvature": "not used by wrf.exe", "do_gradp": "not used by wrf.exe",
    "coriolis2d": "not used by wrf.exe", "top_radiation": "not used by wrf.exe",
    "chem_adv_opt": "WRF-Chem only (not used by wrf.exe without WRF_CHEM)",
    # swinit only (Dudhia shortwave, translated with ra_sw_physics = 1)
    "swrad_scat": "read by the Dudhia shortwave scheme only",
    # adaptive time step only (translated with use_adaptive_time_step = .true.); max_time_step also by
    # nwp_diagnostics
    "target_cfl": "adaptive time step only", "target_hcfl": "adaptive time step only",
    "max_step_increase_pct": "adaptive time step only", "starting_time_step": "adaptive time step only",
    "starting_time_step_den": "adaptive time step only", "max_time_step": "adaptive time step only",
    "max_time_step_den": "adaptive time step only", "min_time_step": "adaptive time step only",
    "min_time_step_den": "adaptive time step only", "adaptation_domain": "adaptive time step only",
    "step_to_output_time": "adaptive time step only",
    # real.exe only (wrf.exe reads its wrfinput / wrfbdy)
    **{k: "real.exe only" for k in (
        "use_surface", "force_sfc_in_vinterp", "lowest_lev_from_sfc", "use_levels_below_ground", "zap_close_levels",
        "interp_type", "extrap_type", "t_extrap_type", "linear_interp", "lagrange_order", "interp_theta",
        "adjust_heights", "sfcp_to_sfcp", "smooth_cg_topo", "rh2qv_method", "rh2qv_wrt_liquid", "qv_max_p_safe",
        "qv_max_flag", "qv_max_value", "qv_min_p_safe", "qv_min_flag", "qv_min_value", "use_sh_qv", "aggregate_lu",
        "use_tavg_for_tsk", "use_maxw_level", "maxw_above_this_level", "maxw_horiz_pres_diff", "use_trop_level",
        "trop_horiz_pres_diff", "max_dz", "auto_levels_opt", "eta_levels")},
    # restart runs only (restart = .true. is rejected)
    "override_restart_timers": "restart runs only", "write_hist_at_0h_rst": "restart runs only",
    # time series files (written only with a tslist file), the history read of iofields_filename
    "max_ts_locs": "time series (tslist) only", "ts_buf_size": "time series (tslist) only",
    "max_ts_level": "time series (tslist) only", "tslist_unstagger_winds": "time series (tslist) only",
    "ignore_iofields_warning": "read by the history output from namelist.input",
    # damping layer parameters without damp_opt, tracers' PBL mixing without tracers (tracer_opt is rejected)
    "zdamp": "damp_opt = 0", "dampcoef": "damp_opt = 0", "tracer_pblmix": "tracer_opt = 0",
    # Noah-MP SNICAR snow albedo (opt_alb = 3 is rejected)
    **{k: "SNICAR (opt_alb = 3) only" for k in (
        "snicar_aerosol_readtable", "snicar_bandnumber_opt", "snicar_dustoptics_opt", "snicar_rtsolver_opt",
        "snicar_snowbc_intmix", "snicar_snowdust_intmix", "snicar_snowoptics_opt", "snicar_snowshape_opt",
        "snicar_solarspec_opt", "snicar_use_aerosol", "snicar_use_oc")},
    # check_a_mundo turns the NSSL options off without NSSL microphysics (mp_physics 17 / 18 read them: nssl_options)
    **{k: "NSSL microphysics only (check_a_mundo resets it)" for k in (
        "nssl_2moment_on", "nssl_hail_on", "nssl_density_on", "nssl_3moment", "nssl_ccn_on")},
    "tc": "tc.exe (bogus vortex) only",
    # radiation_driver reads it only with cu_physics = 10 (KF-CuP, rejected)
    "shallowcu_forced_ra": "KF-CuP (cu_physics = 10) only",
    # grid nudging: the spectral nudging options (read with grid_fdda = 2) and the surface analysis nudging ones
    # (grid_sfdda, rejected; check_a_mundo zeroes the sgfdda end and interval without it)
    **{k: "spectral nudging (grid_fdda = 2) only" for k in (
        "gph", "if_no_pbl_nudging_ph", "if_zfac_ph", "k_zfac_ph", "dk_zfac_uv", "dk_zfac_t", "dk_zfac_ph",
        "dk_zfac_q", "xwavenum", "ywavenum", "ktrop")},
    **{k: "surface analysis nudging (grid_sfdda) only" for k in (
        "guv_sfc", "gt_sfc", "gq_sfc", "rinblw", "sgfdda_inname", "sgfdda_interval", "sgfdda_interval_d",
        "sgfdda_interval_h", "sgfdda_interval_m", "sgfdda_interval_s", "sgfdda_interval_y", "sgfdda_begin_y",
        "sgfdda_begin_d", "sgfdda_begin_h", "sgfdda_begin_m", "sgfdda_begin_s", "sgfdda_end_y", "sgfdda_end_d",
        "sgfdda_end_h", "sgfdda_end_m", "sgfdda_end_s", "io_form_sgfdda")},
    # analysis nudging options without grid_fdda (check_a_mundo zeroes the gfdda end and interval; STEPFG of the
    # restart file comes from namelist.input)
    # observation nudging: its options without obs_nudge_opt = 1, its printouts and the options WRF 4.8 does not use
    **{k: "obs_nudge_opt = 1 only" for k in [o for o, _ in OBS_DOM_OPTIONS + OBS_ONE_OPTIONS]},
    **{k: "observation nudging printouts only" for k in (
        "obs_ipf_errob", "obs_ipf_nudob", "obs_ipf_in4dob", "obs_ipf_init", "obs_npfi", "obs_prt_max")},
    "obs_rinsig": "not used by WRF 4.8's observation nudging", "fdda_start": "not used by WRF 4.8's observation nudging",
    **{k: "grid_fdda = 1 / 2 only" for k in (
        "gfdda_inname", "io_form_gfdda", "gfdda_interval", "gfdda_interval_d", "gfdda_interval_h", "gfdda_interval_m",
        "gfdda_interval_s", "gfdda_interval_y", "gfdda_begin_y", "gfdda_begin_d", "gfdda_begin_h", "gfdda_begin_m",
        "gfdda_begin_s", "gfdda_end_y", "gfdda_end_d", "gfdda_end_h", "gfdda_end_m", "gfdda_end_s", "guv", "gt", "gq",
        "fgdt", "fgdtzero", "if_no_pbl_nudging_uv", "if_no_pbl_nudging_t", "if_no_pbl_nudging_q", "if_zfac_uv",
        "k_zfac_uv", "if_zfac_t", "k_zfac_t", "if_zfac_q", "k_zfac_q", "if_ramping", "dtramp_min")},
}

# grid nudging (grid_fdda = 1, PSUFDDAGD): the &fdda options CPPWRF reads, with WRF's Registry defaults (all
# max_domains entries but if_ramping and dtramp_min, domain 1's)
FDDA_OPTIONS = (
    ("gfdda_interval_m", 0), ("gfdda_end_h", 0), ("guv", 0.0), ("gt", 0.0), ("gq", 0.0), ("fgdt", 0.0),
    ("fgdtzero", 0), ("if_no_pbl_nudging_uv", 0), ("if_no_pbl_nudging_t", 0), ("if_no_pbl_nudging_q", 0),
    ("if_zfac_uv", 0), ("k_zfac_uv", 0), ("if_zfac_t", 0), ("k_zfac_t", 0), ("if_zfac_q", 0), ("k_zfac_q", 0),
)
# spectral nudging (grid_fdda = 2, module_fdda_spnudging.F; domain 1 only in CPPWRF): its further &fdda options,
# WRF's Registry defaults (max_domains entries but ktrop)
SPNUDGING_OPTIONS = (
    ("gph", 0.0), ("xwavenum", 0), ("ywavenum", 0), ("if_no_pbl_nudging_ph", 0), ("if_zfac_ph", 0), ("k_zfac_ph", 0),
    ("dk_zfac_uv", 1), ("dk_zfac_t", 1), ("dk_zfac_ph", 1), ("dk_zfac_q", 1),
)


def _same_value(v: Any, default: Any) -> bool:
    """A namelist value equal to the Registry default (numbers by value, text without surrounding blanks)."""
    if isinstance(v, bool) or isinstance(default, bool):
        return v is default or (isinstance(v, bool) and isinstance(default, bool) and v == default)
    if isinstance(v, (int, float)) and isinstance(default, (int, float)):
        return float(v) == float(default)
    return str(v).strip() == str(default).strip()


def _format_num(val: Any) -> str:
    """Format integer or float cleanly for INI."""
    if isinstance(val, bool):
        return "true" if val else "false"
    if isinstance(val, int):
        return str(val)
    if isinstance(val, float):
        if val.is_integer():
            return str(int(val))
        return repr(val)  # shortest text of the same double: WRF reads the namelist real in full
    return str(val)


# -----------------------------------------------------------------------------
# Translation Engine
# -----------------------------------------------------------------------------

class WrfTranslator:
    """Translates parsed WRF namelist into CPPWRF INI configuration."""

    def __init__(self, namelist: Dict[str, Dict[str, List[Any]]],
                 namelist_path: str = "",
                 override_case: Optional[str] = None,
                 real_dir: Optional[str] = None,
                 table_dir: Optional[str] = None,
                 output_format: str = "native",
                 explicit_files: bool = False,
                 vortex_following: bool = False):
        self.nml = namelist
        self.namelist_path = os.path.abspath(namelist_path) if namelist_path else ""
        self.override_case = override_case
        self.real_dir = real_dir
        self.table_dir = table_dir
        self.output_format = output_format
        self.explicit_files = explicit_files
        # the namelist is for a wrf.exe built with vortex following (configure nesting 3, -DVORTEX_CENTER)
        self.vortex_following = vortex_following

        self.warnings: List[str] = []
        self.errors: List[str] = []
        self.notices: List[str] = []
        self.used_keys: Set[Tuple[str, str]] = set()
        self._max_dom: int = 1
        self._real_nml: Optional[str] = None  # real.dir's namelist.input (real cases)

    def warn(self, msg: str):
        self.warnings.append(msg)

    def error(self, msg: str):
        self.errors.append(msg)

    def nssl_options(self, mp_physics: int):
        """NSSL microphysics (mp_physics 17 / 18): check_a_mundo's settings must be mp_physics 18's defaults
        (2-moment, hail, CCN, graupel and hail volume); every nssl_2mom_init parameter its Registry default."""
        if self._max_dom > 1:
            self.warn(f"WRF mp_physics = {mp_physics} (NSSL) with nests: CPPWRF matches WRF in FP64 only (the FP32 "
                      "build refuses it: no real*4 reference).")
        if "nssl_mp_params" in self.nml:
            self.error("WRF namelist group &nssl_mp_params (nssl_2mom_init's module settings) is not supported by "
                       "CPPWRF.")
        # check_a_mundo: mp_physics 17 sets 2-moment, hail, CCN and density 2 whatever the namelist says; for
        # mp_physics 18 any negative value (< 0) of those four flags selects its default (1, 1, 1, 2)
        flags = {"nssl_2moment_on": (-1, 1), "nssl_hail_on": (-1, 1), "nssl_ccn_on": (-1, 1),
                 "nssl_density_on": (-1, 2), "nssl_3moment": (0,)}
        for k, ok in flags.items():
            v = self.get_opt("physics", k, ok[0])
            if mp_physics == 17 and k != "nssl_3moment":
                continue
            neg_default = k != "nssl_3moment" and isinstance(v, int) and not isinstance(v, bool) and v < 0
            if not neg_default and v not in ok:
                self.error(f"WRF {k} = {v} with mp_physics = {mp_physics} is not supported by CPPWRF (supported: "
                           f"{' or '.join(str(x) for x in ok)}, mp_physics 18's default).")
            elif neg_default and v != -1:
                self.notice(f"Option &physics.{k} = {v}: set to default {ok[1]} (< 0 in check_a_mundo).")
        params = {"nssl_cccn": 0.5e9, "nssl_alphah": 0.0, "nssl_alphahl": 1.0, "nssl_cnoh": 4.e5, "nssl_cnohl": 4.e4,
                  "nssl_cnor": 8.e5, "nssl_cnos": 3.e6, "nssl_rho_qh": 500.0, "nssl_rho_qhl": 900.0,
                  "nssl_rho_qs": 100.0, "nssl_icdx": 6, "nssl_icdxhl": 6, "nssl_ssat_output": 0}
        for k, d in params.items():
            v = self.get_opt("physics", k, d)
            if float(v) != float(d):
                self.error(f"WRF {k} = {v} is not supported by CPPWRF (only the default {d} is ported).")
        # nssl_2mom_init sets ccn_is_ccna = 1 for 0; 1 runs alike
        v = self.get_opt("physics", "nssl_ccn_is_ccna", 0)
        if v not in (0, 1):
            self.error(f"WRF nssl_ccn_is_ccna = {v} is not supported by CPPWRF (0 or 1).")
        for k in ("nssl_ipelec", "nssl_isaund"):  # electrification only (elec_physics is rejected)
            self.get_opt("physics", k, None)

    def check_supported(self, option: str, value: Any):
        """Error when a WRF option value has no CPPWRF implementation (SUPPORTED_OPTIONS)."""
        table = SUPPORTED_OPTIONS[option]
        if value not in table:
            listed = ", ".join(f"{k} ({v})" for k, v in table.items() if k != 0)
            self.error(f"WRF {option} = {value} is not supported; CPPWRF supports 0, {listed}.")

    def notice(self, msg: str):
        self.notices.append(msg)

    def moving_nest_geometry(self, mid: int, what: str) -> None:
        """A moving nest's ratio and position that CPPWRF's move serves (src/cases/nest_move.cpp)."""
        ratio = self.get_dom_opt("domains", "parent_grid_ratio", mid - 1, 1, fallback_d0=False)
        if isinstance(ratio, int) and ratio > 3:
            # shift_domain_em moves the arrays by parent_grid_ratio points out of the halo (CPPWRF: 3 points)
            self.error(f"{what}the moving nest's parent_grid_ratio = {ratio} > 3 is not supported by CPPWRF.")
        ipos = self.get_dom_opt("domains", "i_parent_start", mid - 1, 1, fallback_d0=False)
        jpos = self.get_dom_opt("domains", "j_parent_start", mid - 1, 1, fallback_d0=False)
        ewe = [self.get_dom_opt("domains", "e_we", d, 0, fallback_d0=False) for d in (0, mid - 1)]
        esn = [self.get_dom_opt("domains", "e_sn", d, 0, fallback_d0=False) for d in (0, mid - 1)]
        if all(isinstance(v, int) and not isinstance(v, bool) for v in [ratio, ipos, jpos] + ewe + esn) and \
                ratio > 0 and not (ipos >= 5 and jpos >= 5 and ipos + ewe[1] // ratio + 5 <= ewe[0] - 1 and
                                   jpos + esn[1] // ratio + 5 <= esn[0] - 1):
            # the intermediate domain's search window (interp_mask_water_field, SINT) inside domain 1's points
            self.error(f"{what}the moving nest d{mid:02d} at i_parent_start {ipos}, j_parent_start "
                       f"{jpos} is too near domain 1's edge for CPPWRF (i_parent_start, j_parent_start >= 5 and "
                       "i_parent_start + e_we / parent_grid_ratio + 5 <= e_we - 1 of domain 1, and in y).")

    def translate_vortex(self, sections: Dict[str, Dict[str, Any]], max_dom: int) -> None:
        """A wrf.exe built with vortex following (configure nesting 3: -DMOVE_NESTS -DVORTEX_CENTER;
        share/mediation_nest_move.F time_for_move2's vortex branch): every nest follows the vortex (the lowest
        track_level height) after each of its parent's steps. [domains] vortex_following, track_level; [d0N]
        vortex_interval, max_vortex_speed, time_to_move, corral_dist (non-default values). The preset move lists are
        not compiled into such a build. CPPWRF moves one nest of domain 1 without nests of its own."""
        num_moves = self.get_opt("domains", "num_moves", 0)
        for mv_key in ("move_id", "move_interval", "move_cd_x", "move_cd_y"):
            self.get_opt_list("domains", mv_key)
        if isinstance(num_moves, int) and not isinstance(num_moves, bool) and num_moves > 0:
            self.warn(f"WRF num_moves = {num_moves}: a wrf.exe built with vortex following ignores the prescribed "
                      "moves (not translated).")
        if max_dom < 2:
            self.warn("vortex following without nests: nothing moves (not translated).")
            for mv_key in ("vortex_interval", "max_vortex_speed", "track_level", "time_to_move", "corral_dist"):
                self.get_opt_list("domains", mv_key)
            return
        parents = [self.get_dom_opt("domains", "parent_id", d, 0, fallback_d0=False) for d in range(max_dom)]
        if max_dom > 2 or parents[1] != 1:
            self.error("WRF vortex following moves every nest; CPPWRF supports one nest of domain 1 (max_dom = 2).")
        self.moving_nest_geometry(2, "vortex following: ")
        self._moving_ids = {2}  # check_moving_nest_physics

        def int_ok(key: str, v: Any, lo: int) -> bool:
            if not isinstance(v, int) or isinstance(v, bool) or v < lo:
                self.error(f"WRF &domains.{key} = {v} is not supported by CPPWRF vortex following (an integer >= "
                           f"{lo}).")
                return False
            return True

        tl = self.get_opt("domains", "track_level", REGISTRY_DEFAULTS["track_level"][1])
        if int_ok("track_level", tl, 1):
            if tl >= 2 ** 24:  # float(track_level) in WRF's real*4 build is exact below 2^24
                self.error(f"WRF &domains.track_level = {tl} Pa is not supported by CPPWRF (< 2^24).")
            elif tl != REGISTRY_DEFAULTS["track_level"][1]:
                self._moves_domains["track_level"] = tl
        for d in range(1, max_dom):
            sec = f"d{d + 1:02d}"
            vals = {}
            for key in ("vortex_interval", "max_vortex_speed", "corral_dist", "time_to_move"):
                v = self.get_dom_opt("domains", key, d, None, fallback_d0=False)
                vals[key] = REGISTRY_DEFAULTS[key][1] if v is None else v
            ok = int_ok("vortex_interval", vals["vortex_interval"], 0)
            ok = int_ok("max_vortex_speed", vals["max_vortex_speed"], 0) and ok
            if ok and (60 * vals["vortex_interval"] > 2 ** 31 - 1 or
                       60 * vals["vortex_interval"] * vals["max_vortex_speed"] > 2 ** 31 - 1):
                # time_for_move2's INTEGER search radius 60 * vortex_interval * max_vortex_speed
                self.error(f"Domain {sec}: 60 * vortex_interval * max_vortex_speed overflows WRF's integer.")
            int_ok("corral_dist", vals["corral_dist"], 1)
            ttm = vals["time_to_move"]
            if isinstance(ttm, bool) or not isinstance(ttm, (int, float)):
                self.error(f"WRF &domains.time_to_move = {ttm}: a number of minutes expected.")
                ok = False
            for key, v in vals.items():
                if not _same_value(v, REGISTRY_DEFAULTS[key][1]) and not isinstance(v, bool):
                    sections.setdefault(sec, {})[key] = float(v) if key == "time_to_move" else v

    def translate_moves(self, sections: Dict[str, Dict[str, Any]], num_moves: int, max_dom: int) -> None:
        """&domains num_moves > 0: WRF's prescribed moves (share/mediation_nest_move.F time_for_move2) as [domains]
        num_moves, move_id, move_interval, move_cd_x, move_cd_y (the first num_moves entries, a missing entry the
        Registry default) and [d0N] corral_dist. CPPWRF moves a nest of domain 1 without nests of its own, by one
        parent cell per move (src/cases/nest_move.cpp)."""
        def entries(key: str) -> List[int]:
            vals = list(self.get_opt_list("domains", key))[:num_moves]
            vals += [REGISTRY_DEFAULTS[key][1]] * (num_moves - len(vals))
            # an entry the namelist skips ("2, , 2"): the Registry default
            vals = [REGISTRY_DEFAULTS[key][1] if v is None else v for v in vals]
            for v in vals:
                if not isinstance(v, int) or isinstance(v, bool):
                    self.error(f"WRF &domains.{key} = {vals}: integers expected.")
            return vals
        ids, ivs, cdx, cdy = (entries(k) for k in ("move_id", "move_interval", "move_cd_x", "move_cd_y"))
        parents = [self.get_dom_opt("domains", "parent_id", d, 0, fallback_d0=False) for d in range(max_dom)]
        active = False
        for k in range(num_moves):
            mid = ids[k]
            if not all(isinstance(v, int) and not isinstance(v, bool) for v in (mid, ivs[k], cdx[k], cdy[k])):
                continue  # reported by entries()
            if ivs[k] < 0:
                self.error(f"WRF move {k + 1}: move_interval = {ivs[k]} must be >= 0 (minutes).")
            # time_for_move2 skips a move with move_interval >= 999999999 (used); no nest of another id asks for it
            if ivs[k] >= 999999999 or mid < 2 or mid > max_dom:
                continue
            active = True
            if any(cdv not in (-1, 0, 1) for cdv in (cdx[k], cdy[k])):
                # med_nest_move: wrf_error_fatal ' invalid move: dx, dy ' when |dx| or |dy| > 1
                self.error(f"WRF move {k + 1}: move_cd_x = {cdx[k]}, move_cd_y = {cdy[k]}: WRF stops with "
                           "'invalid move' (one parent cell per move).")
            if parents[mid - 1] != 1:
                self.error(f"WRF move {k + 1}: move_id = {mid} is a nest of domain {parents[mid - 1]}; CPPWRF "
                           "moves nests of domain 1 only.")
            if mid in parents:
                self.error(f"WRF move {k + 1}: move_id = {mid} has nests of its own; not supported by CPPWRF.")
            if sum(1 for p in parents if p == 1) > 1:
                self.error("WRF moving nests with several nests of domain 1 are not supported by CPPWRF.")
            self.moving_nest_geometry(mid, f"WRF move {k + 1}: ")
        if not active:
            self.warn(f"WRF num_moves = {num_moves}: no move is active (move_id of a nest and move_interval < "
                      "999999999); the moves are not translated.")
            return
        self._moving_ids = {ids[k] for k in range(num_moves)
                            if isinstance(ids[k], int) and isinstance(ivs[k], int) and 2 <= ids[k] <= max_dom
                            and 0 <= ivs[k] < 999999999}
        self._moves_domains = ({
            "num_moves": num_moves,
            "move_id": ",".join(str(v) for v in ids),
            "move_interval": ",".join(str(v) for v in ivs),
            "move_cd_x": ",".join(str(v) for v in cdx),
            "move_cd_y": ",".join(str(v) for v in cdy),
        })  # merged into [domains] below
        corral = self.get_opt_list("domains", "corral_dist")
        for d in range(1, max_dom):
            c = corral[d] if d < len(corral) and corral[d] is not None else REGISTRY_DEFAULTS["corral_dist"][1]
            if not isinstance(c, int) or isinstance(c, bool) or c < 1:
                self.error(f"Domain d{d + 1:02d}: corral_dist = {c} is not supported (an integer >= 1: the nest "
                           "keeps 2 parent cells from domain 1's edge).")
            elif c != REGISTRY_DEFAULTS["corral_dist"][1]:
                sections.setdefault(f"d{d + 1:02d}", {})["corral_dist"] = c

    def get_opt_list(self, group: str, key: str) -> List[Any]:
        grp = self.nml.get(group, {})
        self.used_keys.add((group, key))
        return grp.get(key, [])

    def get_dom_opt(self, group: str, key: str, dom_idx: int, default: Any = None,
                    fallback_d0: bool = True) -> Any:
        vals = self.get_opt_list(group, key)
        if not vals:
            return default
        if dom_idx < len(vals):
            return vals[dom_idx]
        if fallback_d0:
            return vals[0]
        return default

    def get_opt(self, group: str, key: str, default: Any = None) -> Any:
        grp = self.nml.get(group, {})
        self.used_keys.add((group, key))
        vals = grp.get(key, [])
        if not vals:
            return default
        if len(vals) > 1 and self._max_dom == 1:
            self.warn(f"Option &{group}.{key} has {len(vals)} values {vals}; selecting domain 1 value ({vals[0]}).")
        return vals[0]

    def has_opt(self, group: str, key: str) -> bool:
        grp = self.nml.get(group, {})
        return key in grp and len(grp[key]) > 0

    def domain_date_part(self, key: str, d: int) -> int:
        """&time_control start_* / end_* of domain d+1: a missing entry is the Registry default (WRF's namelist read)."""
        vals = self.get_opt_list("time_control", key)
        v = vals[d] if d < len(vals) and vals[d] is not None else REGISTRY_DEFAULTS[key][1]
        return int(v)

    def domain_date(self, which: str, d: int) -> datetime.datetime:
        # WRFU_TimeSet: hours, minutes and seconds beyond their range carry over (end_minute = 120)
        y, mo, dy, h, mi, se = (self.domain_date_part(f"{which}_{p}", d)
                                for p in ("year", "month", "day", "hour", "minute", "second"))
        return datetime.datetime(y, mo, dy) + datetime.timedelta(hours=h, minutes=mi, seconds=se)

    def check_entry_counts(self):
        """WRF's namelist read (config_reads.inc, READ ... ERR=9201) stops on more values than a single-entry option
        holds."""
        for group, opts in self.nml.items():
            for key, vals in opts.items():
                reg = REGISTRY_DEFAULTS.get(key)
                if reg and reg[0] == group and reg[2] == "1" and len(vals) > 1:
                    self.error(f"WRF &{group}.{key} takes one value, the namelist gives {len(vals)}; "
                               "WRF's namelist read stops with an error.")

    def pad_max_domains(self):
        """A max_domains option with fewer entries than max_dom: WRF's namelist read leaves the missing domains at the
        Registry default (not domain 1's value); check_a_mundo copies domain 1's km_opt and diff_opt into -1 entries.
        Only the groups whose options change results (the output and file options are handled where they are read)."""
        # elements no assignment reached (key(i) = ..., null values): the Registry default
        for group, opts in self.nml.items():
            for key, vals in opts.items():
                if key in REGISTRY_DEFAULTS and REGISTRY_DEFAULTS[key][0] == group:
                    vals[:] = [REGISTRY_DEFAULTS[key][1] if v is None else v for v in vals]
        for group in ("physics", "dynamics", "fdda", "stoch", "fire", "noah_mp"):
            for key, vals in self.nml.get(group, {}).items():
                if key in ("km_opt", "diff_opt") and vals and vals[0] != -1:  # check_a_mundo: -1 entries take d01's
                    vals[1:] = [vals[0] if v == -1 else v for v in vals[1:]]
                if (group, key) not in MAX_DOMAINS_DEFAULTS or not 0 < len(vals) < self._max_dom:
                    continue
                default = MAX_DOMAINS_DEFAULTS[(group, key)]
                if key in ("km_opt", "diff_opt") and default == -1:
                    default = vals[0]
                vals.extend([default] * (self._max_dom - len(vals)))

    def check_input_intervals(self, sections: Dict[str, Dict[str, Any]], max_dom: int):
        """auxinput4_interval (sst_update = 1) and gfdda_interval_m (grid_fdda = 1) must be multiples of the domain's
        time step: WRF's AUXINPUT4 / AUXINPUT10 alarm rings at the first step at or past each interval
        (ESMF_ClockAdvance), input_wrf then finds no wrflowinp / wrffdda record of that time and stops
        ("Could not find matching time in input file", share/input_wrf.F). A nest's time step is its parent's divided
        by parent_time_step_ratio."""
        from fractions import Fraction
        if sections["time"].get("adaptive"):
            return  # sst_update and grid_fdda are rejected with the adaptive time step
        n = max(1, max_dom)
        dts: List[Fraction] = []
        for d in range(n):
            if d == 0:
                num = self.get_opt("domains", "time_step_fract_num", 0) or 0
                den = self.get_opt("domains", "time_step_fract_den", 1) or 1
                dt = Fraction(int(self.get_opt("domains", "time_step", 60))) + (Fraction(int(num), int(den)) if num else 0)
            else:
                p = self.get_dom_opt("domains", "parent_id", d, 0, fallback_d0=False)
                r = self.get_dom_opt("domains", "parent_time_step_ratio", d, 1, fallback_d0=False)
                p = p - 1 if isinstance(p, int) and 1 <= p <= d else 0
                dt = dts[p] / (r if isinstance(r, int) and r >= 1 else 1)
            dts.append(dt)

        def check(key, minutes, d, what):
            if isinstance(minutes, (int, float)) and minutes > 0 and dts[d] > 0 and \
                    (Fraction(minutes).limit_denominator(10**6) * 60) % dts[d] != 0:
                self.error(f"WRF {key} = {minutes:g} min (domain {d + 1}) is not a multiple of its time step "
                           f"{float(dts[d]):g} s: WRF's alarm rings at the first step past the interval, input_wrf "
                           f"finds no {what} record of that time and stops ('Could not find matching time in input "
                           "file').")
        if sections.get("phys", {}).get("sst_update") == 1:
            for d in range(n):
                iv = self.get_opt("time_control", "auxinput4_interval", 0) if d == 0 else \
                    self.get_dom_opt("time_control", "auxinput4_interval", d, 0, fallback_d0=False)
                check("auxinput4_interval", iv, d, "wrflowinp")
        for d in range(n):
            if self.get_dom_opt("fdda", "grid_fdda", d, 0, fallback_d0=False) in (1, 2):
                check("gfdda_interval_m", self.get_dom_opt("fdda", "gfdda_interval_m", d, 0, fallback_d0=False), d,
                      "wrffdda")

    def translate_fdda(self, sections: Dict[str, Dict[str, Any]], max_dom: int, has_physics_suite: bool,
                       case_name: str):
        """grid_fdda = 1 (analysis nudging, phys/module_fddagd_driver.F + module_fdda_psufddagd.F) and grid_fdda = 2
        (spectral nudging, module_fdda_spnudging.F; domain 1 only, the model's FP32 build only) to [fdda], a nest's
        own entries to [d0N] fdda_*; the analyses come from real.exe's wrffdda_d0N (auxinput10)."""
        n = max(1, max_dom)
        gf = [self.get_dom_opt("fdda", "grid_fdda", d, 0, fallback_d0=False) for d in range(n)]
        if all(v == 0 for v in gf):
            return
        for d, v in enumerate(gf):
            if v == 2 and d > 0:
                self.error(f"WRF grid_fdda = 2 (spectral nudging) on a nest (domain {d + 1}) is not supported by "
                           "CPPWRF (domain 1 only).")
            elif v not in (0, 1, 2):
                self.error(f"WRF grid_fdda = {v} is not supported; CPPWRF supports 0, 1 and 2 (domain {d + 1}).")
        if 2 in gf and n > 1:
            self.error("WRF grid_fdda = 2 (spectral nudging) with nests is not supported by CPPWRF.")
        if case_name != "real" or not has_physics_suite:
            self.error(f"WRF grid_fdda = {max(gf)} needs a real-data case with the physics suite in CPPWRF.")
        if self.get_opt("domains", "use_adaptive_time_step", False):
            self.error(f"WRF grid_fdda = {max(gf)} with use_adaptive_time_step is not supported by CPPWRF.")
        if self.get_opt("fdda", "io_form_gfdda", 2) != 2:
            self.error(f"WRF grid_fdda = {max(gf)} needs io_form_gfdda = 2 (NetCDF) in CPPWRF.")
        for d in range(n):
            if gf[d] not in (1, 2):
                continue
            dv = lambda k, df=0: self.get_dom_opt("fdda", k, d, df, fallback_d0=False)
            # fddagd_driver's fatal checks (module_fddagd_driver.F:353-424)
            for u in ("y", "d", "h", "m", "s"):
                if dv(f"gfdda_begin_{u}") != 0:
                    self.error("WRF currently assumes analysis nudging starts at the model start time and so analysis "
                               f"nudging start time cannot be specified via gfdda_begin_{u} (domain {d + 1}).")
            for u in ("y", "d", "m", "s"):
                if dv(f"gfdda_end_{u}") != 0:
                    self.error(f"The option gfdda_end_{u} is ignored, use gfdda_end_h instead (WRF stops; domain {d + 1}).")
            for u in ("y", "d", "h", "s"):
                if dv(f"gfdda_interval_{u}") != 0:
                    self.error(f"The option gfdda_interval_{u} is ignored, use gfdda_interval_m instead (WRF stops; "
                               f"domain {d + 1}).")
            # set_timekeeping_alarms: gfdda_begin / gfdda_end (minutes) set the auxinput10 alarm when the _m entry is 0
            for k in ("gfdda_begin", "gfdda_end"):
                if dv(k) != 0:
                    self.error(f"WRF {k} = {dv(k)} (minutes) is not supported; CPPWRF reads gfdda_end_h.")
            if dv("gfdda_interval_m") <= 0:
                self.error(f"In grid FDDA, gfdda_interval_m must be > 0 (WRF stops; domain {d + 1}).")
            self.get_dom_opt("fdda", "gfdda_interval", d, 0, fallback_d0=False)  # ignored: gfdda_interval_m > 0
            for k, name in (("guv", "Guv"), ("gt", "Gt"), ("gq", "Gq")) + ((("gph", "Gph"),) if gf[d] == 2 else ()):
                if float(dv(k, 0.0)) < 0.0:
                    self.error(f"In grid FDDA, {name} must be positive (WRF stops; domain {d + 1}).")
            if gf[d] == 2:
                for k in ("dk_zfac_uv", "dk_zfac_t", "dk_zfac_ph", "dk_zfac_q"):
                    if dv(k, 1) == 0:  # float(k - kpbl) / float(dk_zfac) in spectral_nudging
                        self.error(f"WRF {k} = 0 with grid_fdda = 2 divides by zero in spectral_nudging (domain "
                                   f"{d + 1}).")
        fd: Dict[str, Any] = {"grid_fdda": gf[0]}
        for k, df in FDDA_OPTIONS:
            fd[k] = self.get_dom_opt("fdda", k, 0, df, fallback_d0=False)
        fd["if_ramping"] = self.get_opt("fdda", "if_ramping", 0)
        fd["dtramp_min"] = self.get_opt("fdda", "dtramp_min", 0.0)
        if gf[0] == 2:
            for k, df in SPNUDGING_OPTIONS:
                fd[k] = self.get_dom_opt("fdda", k, 0, df, fallback_d0=False)
            fd["ktrop"] = self.get_opt("fdda", "ktrop", 0)
            self.notice("grid_fdda = 2 (spectral nudging): CPPWRF's FP32 build only (WRF's -r8 build passes real(8) "
                        "arrays to FFTPACK5's real(kind=4) routines and stops). The water vapor differences are "
                        "filtered as in WRF's dmpar build; WRF's serial build leaves them unfiltered (its STUBMPI "
                        "transposes are empty): for that build's result set the CPPWRF-only key "
                        "fdda.spnudging_serial_q = true (cppwrf-wrf --set fdda.spnudging_serial_q=true).")
        sections["fdda"] = fd
        for d in range(1, n):
            tag = f"d{d + 1:02d}"
            if gf[d] != gf[0]:
                sections.setdefault(tag, {})["fdda_grid_fdda"] = gf[d]
            for k, df in FDDA_OPTIONS:
                v = self.get_dom_opt("fdda", k, d, df, fallback_d0=False)
                if v != fd[k]:
                    sections.setdefault(tag, {})[f"fdda_{k}"] = v
        # auxinput10_inname = gfdda_inname (default "gfdda_d<domain>"); real.exe writes wrffdda_d0N
        inname = str(self.get_opt("fdda", "gfdda_inname", "gfdda_d<domain>")).strip("'\"")
        if any(t != "<domain>" for t in re.findall(r"<[^>]*>", inname)):
            # construct_filename2a expands <date>, <year>, ... (one file per time); the model reads one file
            self.error(f"WRF gfdda_inname = '{inname}': only <domain> is supported in the file name.")
        if "<domain>" not in inname and n > 1 and any(v == 1 for v in gf[1:]):
            self.error(f"WRF gfdda_inname = '{inname}' without <domain> names one file for every domain.")
        if inname != "wrffdda_d<domain>":
            for d in range(n):
                if gf[d] not in (1, 2):
                    continue
                name = inname.replace("<domain>", f"{d + 1:02d}")
                if d == 0:
                    sections.setdefault("real", {})["wrffdda"] = name
                else:
                    sections.setdefault(f"d{d + 1:02d}", {})["wrffdda"] = name

    def translate_obs(self, sections: Dict[str, Dict[str, Any]], max_dom: int, has_physics_suite: bool,
                      case_name: str):
        """obs_nudge_opt = 1 (observation nudging, phys/module_fddaobs_driver.F, module_fddaobs_rtfdda.F,
        share/wrf_fddaobs_in.F) to [fdda] obs_*, a nest's own max_domains entries to [d0N] fdda_obs_*; the
        observations come from OBS_DOMAIN<id>01 in the case directory. Values not proven against WRF are errors."""
        n = max(1, max_dom)
        on = [self.get_dom_opt("fdda", "obs_nudge_opt", d, 0, fallback_d0=False) for d in range(n)]
        if all(v == 0 for v in on):
            return
        for d, v in enumerate(on):
            if v not in (0, 1):
                self.error(f"WRF obs_nudge_opt = {v} is not supported; CPPWRF supports 0 and 1 (domain {d + 1}).")
        if case_name != "real" or not has_physics_suite:
            self.error("WRF obs_nudge_opt = 1 needs a real-data case with the physics suite in CPPWRF.")
        if self.get_opt("domains", "use_adaptive_time_step", False) is True:
            self.error("WRF obs_nudge_opt = 1 with use_adaptive_time_step is not supported by CPPWRF.")
        if n > 9:
            self.error("WRF obs_nudge_opt = 1 with more than 9 domains (OBS_DOMAIN<id>01) is not supported.")
        one = {k: self.get_opt("fdda", k, df) for k, df in OBS_ONE_OPTIONS}
        dom = [{k: self.get_dom_opt("fdda", k, d, df, fallback_d0=False) for k, df in OBS_DOM_OPTIONS} for d in range(n)]
        for k in ("obs_idynin", "obs_scl_neg_qv_innov", "obs_sfc_scheme_horiz", "obs_sfc_scheme_vert"):
            if one[k] not in (0, 1):
                self.error(f"WRF {k} = {one[k]} is not supported (0 or 1).")
        if one["max_obs"] <= 0:
            self.error("WRF obs_nudge_opt = 1 needs max_obs > 0 (wrf.exe stops at the first observation, STOP 122).")
        if not 0 < float(one["obs_dpsmx"]) <= 10:
            self.error(f"WRF obs_dpsmx = {one['obs_dpsmx']}: wrf.exe stops (it must be > 0 and <= 10).")
        if one["obs_idynin"] == 1 and float(one["obs_dtramp"]) == 0:
            self.error("WRF obs_idynin = 1 with obs_dtramp = 0 is not supported (fddaobs_driver divides by 0).")
        if one["obs_sfc_scheme_vert"] == 0:
            zmax, fmin, rmin = (float(one[k]) for k in ("obs_nudgezmax", "obs_nudgezfullmin", "obs_nudgezrampmin"))
            if zmax <= 0 or fmin < 0 or rmin < 0 or zmax < fmin + rmin:
                self.error("WRF obs_nudgezmax / obs_nudgezfullmin / obs_nudgezrampmin: wrf.exe stops (fddaobs_init).")
        for d in range(n):
            if on[d] != 1:
                continue
            dv = dom[d]
            for k in ("obs_nudge_wind", "obs_nudge_temp", "obs_nudge_mois", "obs_no_pbl_nudge_uv",
                      "obs_no_pbl_nudge_t", "obs_no_pbl_nudge_q"):
                if dv[k] not in (0, 1):
                    self.error(f"WRF {k} = {dv[k]} is not supported (0 or 1; domain {d + 1}).")
            if dv["obs_nudge_pstr"] != 0:
                self.error(f"WRF obs_nudge_pstr = {dv['obs_nudge_pstr']}: not used by WRF 4.8, not supported "
                           f"(domain {d + 1}).")
            if dv["obs_ionf"] < 1:
                self.error(f"WRF obs_ionf = {dv['obs_ionf']} must be >= 1 (domain {d + 1}).")
            if dv["obs_prt_freq"] <= 0:
                self.error(f"WRF obs_prt_freq = {dv['obs_prt_freq']}: wrf.exe stops (domain {d + 1}).")
        fd = sections.setdefault("fdda", {})
        fd["obs_nudge_opt"] = on[0]
        for k, _ in OBS_DOM_OPTIONS:
            fd[k] = dom[0][k]
        for k, _ in OBS_ONE_OPTIONS:
            fd[k] = one[k]
        for d in range(1, n):
            tag = f"d{d + 1:02d}"
            if on[d] != on[0]:
                sections.setdefault(tag, {})["fdda_obs_nudge_opt"] = on[d]
            for k, _ in OBS_DOM_OPTIONS:
                if dom[d][k] != dom[0][k]:
                    sections.setdefault(tag, {})[f"fdda_{k}"] = dom[d][k]

    def history_seconds(self, d: int) -> int:
        """History interval of domain index d in seconds (set_timekeeping_alarms.inc; 0: none)."""
        def v(key):
            return self.get_dom_opt("time_control", key, d, 0, fallback_d0=False) or 0
        m = v("history_interval_m") or v("history_interval")
        return v("history_interval_d") * 86400 + v("history_interval_h") * 3600 + m * 60 + v("history_interval_s")

    def translate_adaptive(self, sections: Dict[str, Dict[str, Any]], case_name: str, total_s: int):
        """use_adaptive_time_step = .true. (dyn_em/adapt_timestep_em.F, start_em.F): d01's options to [time]."""
        if case_name != "real":
            self.error("WRF use_adaptive_time_step is ported for real-data runs only.")
        if self._max_dom > 1:
            self.error("WRF use_adaptive_time_step with nests (max_dom > 1: adaptation_domain, the nests' time steps "
                       "from the parent's) is not supported by CPPWRF.")
        if self.get_opt("physics", "sst_update", 0) != 0:
            self.error("WRF use_adaptive_time_step with sst_update = 1 is not supported by CPPWRF (the auxinput4 alarm "
                       "of an adaptive clock is not ported).")
        t = sections["time"]
        t["adaptive"] = True
        for key, default in (("target_cfl", 1.2), ("target_hcfl", 0.84), ("max_step_increase_pct", 5),
                             ("starting_time_step", -1), ("starting_time_step_den", 0), ("max_time_step", -1),
                             ("max_time_step_den", 0), ("min_time_step", -1), ("min_time_step_den", 0)):
            val = self.get_opt("domains", key, default)
            if val != default:
                t[key] = val
        if not self.get_opt("domains", "step_to_output_time", True):
            t["step_to_output_time"] = False
        self.get_opt("domains", "adaptation_domain", 1)  # nests only (max_dom = 2)
        hs = self.history_seconds(0)
        if hs <= 0 and t.get("step_to_output_time", True):
            self.error("WRF use_adaptive_time_step with step_to_output_time needs a history interval "
                       "(WRF takes mod(time, 0)).")
        t["history_interval_s"] = hs
        # Registry default 10800 (adapt_timestep steps to the boundary times; real_case.cpp checks it against wrfbdy)
        t["interval_seconds"] = self.get_opt("time_control", "interval_seconds", 10800)

    def history_steps(self, d: int, dt: float, fallback: int) -> int:
        """Steps between the history frames of domain index d (set_timekeeping_alarms.inc: the interval is
        history_interval_d + _h + _m + _s, history_interval_m 0 taking history_interval; a domain without an entry
        has the Registry default 0, and no interval means no history). The alarm rings at the first step at or past
        each multiple of the interval: with WRF-format output only a multiple of the time step is ported. Native
        output without an interval keeps `fallback`."""
        def v(key):
            return self.get_dom_opt("time_control", key, d, 0, fallback_d0=False) or 0
        m = v("history_interval_m") or v("history_interval")
        sec = v("history_interval_d") * 86400 + v("history_interval_h") * 3600 + m * 60 + v("history_interval_s")
        wrf_files = self.output_format in ("wrfout", "both")
        tag = f"Domain d{d + 1:02d}: " if d > 0 else ""
        if sec <= 0:
            if wrf_files:
                self.error(f"{tag}WRF writes no history without a history interval (history_interval, "
                           "history_interval_d/h/m/s); not supported by CPPWRF.")
            return fallback
        steps = sec / dt
        if wrf_files and abs(steps - round(steps)) > 1e-9 * steps:
            self.error(f"{tag}WRF history interval {sec} s is not a multiple of the time step {dt:g} s (WRF's alarm then "
                       "rings at the first step past each interval): not supported by CPPWRF.")
        return max(1, round(steps))

    def check_history_stream(self):
        """History and auxiliary history stream options CPPWRF does not port (registry.io_boilerplate); the output
        file options only with WRF-format output."""
        self.check_iofields_input()
        # nwp_diagnostics: translate_nwp_diagnostics
        if self.output_format not in ("wrfout", "both"):
            return
        for key in ("history_begin", "history_begin_y", "history_begin_d", "history_begin_h", "history_begin_m",
                    "history_begin_s", "history_end", "history_end_y", "history_end_d", "history_end_h", "history_end_m",
                    "history_end_s"):
            if any(x not in (0, None) for x in self.get_opt_list("time_control", key)[:max(1, self._max_dom)]):
                self.error(f"WRF {key} is not supported (CPPWRF writes the history from the start to the end).")
        self.check_outname("history_outname", "wrfout_d<domain>_<date>")
        io_form = self.get_opt("time_control", "io_form_history", 2)
        if io_form != 2:
            self.error(f"WRF io_form_history = {io_form} is not supported; CPPWRF writes NetCDF (2).")
        # med_hist_out: an auxiliary history stream with an interval and an io_form writes auxhistN files
        for n in range(1, 25):
            if n == 3 and self.get_opt("time_control", "output_diagnostics", 0) == 1:
                continue  # auxhist3 of output_diagnostics (auxhist3_minutes)
            if (n == 22 and self.get_opt("diags", "z_lev_diags", 0) == 1) or \
                    (n == 23 and self.get_opt("diags", "p_lev_diags", 0) == 1):
                continue  # the streams of z_lev_diags / p_lev_diags (translate_level_diags)
            iv = [x for k in ("", "_d", "_h", "_m", "_s")
                  for x in self.get_opt_list("time_control", f"auxhist{n}_interval{k}")[:max(1, self._max_dom)]]
            if any(x not in (0, None) for x in iv) and self.get_opt("time_control", f"io_form_auxhist{n}", 0) != 0:
                self.error(f"WRF auxhist{n} output (auxhist{n}_interval, io_form_auxhist{n}) is not supported by CPPWRF.")

    def auxhist3_minutes(self, d: int, dt: float) -> int:
        """output_diagnostics = 1 (clwrf_output_calc, module_diag_cl.F): domain index d's auxhist3_interval in minutes,
        the statistics interval clwrfH and the AUXHIST3_ALARM. A domain without an entry has 0 and stops wrf.exe
        (module_diagnostics_driver.F:771); the _d/_h/_m/_s/_y forms and begin / end times are not ported; with an
        interval that is not a multiple of the time step WRF's alarm rings past the interval (not ported)."""
        tag = f"Domain d{d + 1:02d}: " if d > 0 else ""
        iv = self.get_dom_opt("time_control", "auxhist3_interval", d, 0, fallback_d0=False) or 0
        if iv <= 0:
            self.error(f"{tag}WRF output_diagnostics = 1 without auxhist3_interval: wrf.exe stops (\"CLWRF: ERROR -- "
                       "error -- ERROR -- error : NO 'auxhist3_interval' has been defined in 'namelist.input'\").")
            return 0
        steps = iv * 60.0 / dt
        if abs(steps - round(steps)) > 1e-9 * steps:
            self.error(f"{tag}WRF auxhist3_interval = {iv} min is not a multiple of the time step {dt:g} s: not "
                       "supported by CPPWRF.")
        return iv

    def translate_nwp_diagnostics(self, sections, has_physics_suite: bool):
        """nwp_diagnostics = 1 (diagnostic_output_nwp, module_diag_nwp.F, and cal_helicity): [phys] nwp_diagnostics and
        d01's namelist history_interval (minutes: WRF's grid%history_interval, which sets the reset period
        idump = history_interval*60/dt even when the history interval is given by history_interval_m / _s; the
        nests' entries: [d0N] phys_nwp_history_interval). check_a_mundo sets do_radar_ref = 1 (REFL_10CM,
        REFD_MAX). The fields need the column physics."""
        nwp = self.get_opt("time_control", "nwp_diagnostics", 0)
        if nwp == 0:
            return
        if nwp != 1:
            self.error(f"WRF nwp_diagnostics = {nwp} is not supported (WRF computes the diagnostics for 1 only).")
            return
        if not has_physics_suite:
            self.error("WRF nwp_diagnostics = 1 needs the column physics (U10 / V10, phy_prep's p8w and rho) in "
                       "CPPWRF.")
            return
        hi = self.get_dom_opt("time_control", "history_interval", 0, 0) or 0
        if hi <= 0:
            self.error("WRF nwp_diagnostics = 1 with history_interval = 0 (history_interval_m / _s instead): "
                       "diagnostic_output_nwp divides by history_interval*60/dt (MOD), wrf.exe stops.")
            return
        sections["phys"]["nwp_diagnostics"] = 1
        sections["phys"]["nwp_history_interval"] = hi
        self.warn("WRF nwp_diagnostics = 1: CPPWRF matches WRF in FP64 only (the FP32 build refuses it: no real*4 "
                  "reference).")
        sections["phys"]["do_radar_ref"] = 1

    def translate_output_diagnostics(self, sections, dt: float, has_physics_suite: bool):
        """output_diagnostics = 1: [phys] output_diagnostics and d01's auxhist3_interval (the nests' entries: [d0N]
        phys_auxhist3_interval), [output] auxhist3 with io_form_auxhist3 = 2 (the model takes auxhist3_outname and
        frames_per_auxhist3 from the namelist, as the history's names). The statistics need the column physics."""
        od = self.get_opt("time_control", "output_diagnostics", 0)
        if od == 0:
            return
        if od != 1:
            self.error(f"WRF output_diagnostics = {od} is not supported (WRF computes the statistics for 1 only).")
            return
        if not has_physics_suite:
            self.error("WRF output_diagnostics = 1 needs the column physics (surface layer, land surface, PBL or "
                       "cumulus: T2, Q2, U10, V10, TSK, RAINCV) in CPPWRF.")
            return
        if sections["time"].get("adaptive"):
            self.error("WRF output_diagnostics with use_adaptive_time_step is not supported by CPPWRF.")
        nd = max(1, self._max_dom)
        for k in ("auxhist3_interval_d", "auxhist3_interval_h", "auxhist3_interval_m", "auxhist3_interval_s",
                  "auxhist3_interval_y", "auxhist3_begin", "auxhist3_begin_y", "auxhist3_begin_d", "auxhist3_begin_h",
                  "auxhist3_begin_m", "auxhist3_begin_s", "auxhist3_end", "auxhist3_end_y", "auxhist3_end_d",
                  "auxhist3_end_h", "auxhist3_end_m", "auxhist3_end_s"):
            if any(x not in (0, None) for x in self.get_opt_list("time_control", k)[:nd]):
                self.error(f"WRF {k} is not supported; CPPWRF reads auxhist3_interval (minutes) from the start.")
        sections["phys"]["output_diagnostics"] = 1
        sections["phys"]["auxhist3_interval"] = self.auxhist3_minutes(0, dt)
        self.get_opt_list("time_control", "frames_per_auxhist3")  # read by the model from the namelist
        io_form = self.get_opt("time_control", "io_form_auxhist3", 0)
        if io_form not in (0, 2):
            self.error(f"WRF io_form_auxhist3 = {io_form} is not supported; CPPWRF writes NetCDF (2).")
        elif io_form == 2:
            if self.output_format not in ("wrfout", "both"):
                self.error("WRF io_form_auxhist3 = 2 (auxhist3 files) needs --format wrfout or both.")
            self.check_outname("auxhist3_outname", "auxhist3_d<domain>_<date>")
            sections["output"]["auxhist3"] = True

    def translate_level_diags(self, sections, dt: float, has_physics_suite: bool):
        """p_lev_diags = 1 / z_lev_diags = 1 (module_diag_pld.F / module_diag_zld.F, diagnostics_driver): [diags] with
        the levels and options, [output] auxhist23 / auxhist22 with auxhistN_interval (minutes; the model takes
        auxhistN_outname and frames_per_auxhistN from the namelist; iofields_filename may add fields to the streams).
        check_a_mundo stops wrf.exe without the stream's interval or io_form. Ported for one domain with the column
        physics, an interval that is a multiple of the time step, from the start of the run (not resumed)."""
        for opt, stream, num, levels, missing, what in (
                ("p_lev_diags", 23, "num_press_levels", "press_levels", "p_lev_missing", "pressure-level"),
                ("z_lev_diags", 22, "num_z_levels", "z_levels", "z_lev_missing", "height-level")):
            on = self.get_opt("diags", opt, 0)
            if on == 0:
                continue
            if on != 1:
                self.error(f"WRF {opt} = {on} is not supported (WRF computes the {what} diagnostics for 1 only).")
                continue
            iv = self.get_dom_opt("time_control", f"auxhist{stream}_interval", 0, 0) or 0
            others = [k for k in ("_d", "_h", "_m", "_s", "_y")
                      if any(x not in (0, None) for x in self.get_opt_list("time_control", f"auxhist{stream}_interval{k}"))]
            io_form = self.get_opt("time_control", f"io_form_auxhist{stream}", 0)
            if (iv <= 0 and not others) or io_form == 0:
                self.error(f"WRF {opt} = 1 without auxhist{stream}_interval and io_form_auxhist{stream}: wrf.exe stops "
                           f"(\"--- ERROR: {opt} requires auxhist{stream} file information\").")
                continue
            if others:
                self.error(f"WRF auxhist{stream}_interval{others[0]} is not supported; CPPWRF reads "
                           f"auxhist{stream}_interval (minutes).")
            for k in ("begin", "begin_y", "begin_d", "begin_h", "begin_m", "begin_s", "end", "end_y", "end_d",
                      "end_h", "end_m", "end_s"):
                if any(x not in (0, None) for x in self.get_opt_list("time_control", f"auxhist{stream}_{k}")):
                    self.error(f"WRF auxhist{stream}_{k} is not supported (CPPWRF writes the stream from the start).")
            if io_form != 2:
                self.error(f"WRF io_form_auxhist{stream} = {io_form} is not supported; CPPWRF writes NetCDF (2).")
            if self.output_format not in ("wrfout", "both"):
                self.error(f"WRF {opt} = 1 (auxhist{stream} files) needs --format wrfout or both.")
            if not has_physics_suite:
                self.error(f"WRF {opt} = 1 needs the column physics in CPPWRF (phy_prep's p_hyd / p_hyd_w).")
            if max(1, self._max_dom) > 1:
                self.error(f"WRF {opt} = 1 in a nested run is not supported by CPPWRF.")
            if sections["time"].get("adaptive"):
                self.error(f"WRF {opt} with use_adaptive_time_step is not supported by CPPWRF.")
            steps = iv * 60.0 / dt
            if iv > 0 and abs(steps - round(steps)) > 1e-9 * steps:
                self.error(f"WRF auxhist{stream}_interval = {iv} min is not a multiple of the time step {dt:g} s: not "
                           "supported by CPPWRF.")
            n = self.get_opt("diags", num, 0)
            lv = self.get_opt_list("diags", levels)
            if not isinstance(n, int) or n < 1 or n > len(lv) or any(x is None for x in lv[:n]):
                self.error(f"WRF {opt} = 1 needs {num} >= 1 and that many {levels} (got {num} = {n}, {len(lv)} "
                           "levels): not supported by CPPWRF.")
                continue
            self.check_outname(f"auxhist{stream}_outname", f"auxhist{stream}_d<domain>_<date>")
            self.get_opt_list("time_control", f"frames_per_auxhist{stream}")  # read by the model from the namelist
            d = sections.setdefault("diags", {})
            d[opt] = 1
            d[levels] = ",".join(_format_num(float(x)) for x in lv[:n])
            m = self.get_opt("diags", missing, -999.)
            if m != -999.:
                d[missing] = m
            if opt == "p_lev_diags":
                for k, default, ok in (("use_tot_or_hyd_p", 2, (1, 2)), ("extrap_below_grnd", 1, (1, 2))):
                    v = self.get_opt("diags", k, default)
                    if v not in ok:
                        self.error(f"WRF {k} = {v} is not supported (pld reads 1 or 2).")
                    elif v != default:
                        d[k] = v
            self.get_opt("diags", f"{opt}_dfi", 0)  # digital filter initialisation only
            sections["output"][f"auxhist{stream}"] = True
            sections["output"][f"auxhist{stream}_interval"] = iv
            self.warn(f"WRF {opt} = 1: CPPWRF matches WRF in FP64 only (the FP32 build refuses it: no real*4 "
                      "reference).")

    def check_outname(self, key, default):
        """history_outname / rst_outname: the model names its files as WRF's construct_filename2a (<domain>, <date>,
        <year>, <month>, <day>, <hour>) in output.dir; a directory part or an empty name is not supported."""
        outname = str(self.get_opt("time_control", key, default)).strip()
        if not outname or "/" in outname:
            self.error(f"WRF {key} = '{outname}' is not supported (CPPWRF writes the files into output.dir: a name "
                       "without a directory).")

    def check_iofields_input(self):
        """iofields_filename lines for the input streams i:0 (wrfinput), i:4 (wrflowinp) and i:10 (wrffdda,
        auxinput10): WRF's input_wrf then reads other fields (frame/module_domain.F modify_io_masks1); CPPWRF reads
        those files whole (the model checks it only when it writes WRF's files, not with --format native). Read as WRF
        does: up to the first blank line, lines with a '#' skipped, the first character of the operation and stream
        fields."""
        for d, name in enumerate(self.get_opt_list("time_control", "iofields_filename")[:max(1, self._max_dom)]):
            name = str(name).strip()
            if not name or name == "NONE_SPECIFIED":
                continue
            path = name if os.path.isabs(name) or not self.namelist_path else \
                os.path.join(os.path.dirname(self.namelist_path), name)
            try:
                lines = open(path, errors="replace").read().split("\n")
            except OSError:
                continue  # the model reports it (ignore_iofields_warning)
            strm = None  # WRF's strmtyp_int keeps the last known stream type over a line with an unknown one
            for line in lines:
                line = line.rstrip("\r")[:8000]
                if not line.rstrip(" "):
                    break
                if "#" in line:
                    continue
                # modify_io_masks1: the stream type and id are taken before the field list is checked
                ok1, op = wrf_get_fieldstr(1, ":", line, 1)
                ok2, t = wrf_get_fieldstr(2, ":", line, 1)
                t = t[:1].lower()
                if t in ("h", "i"):
                    strm = t
                ok3, f3 = wrf_get_fieldstr(3, ":", line, 3)
                sid = f3[:3].replace(" ", "")  # READ(strmid,'(I3)'): CHARACTER*3, blanks ignored, one sign
                k = 1 if sid[:1] in ("+", "-") else 0
                if sid and (k == len(sid) or any(ch not in "0123456789" for ch in sid[k:])):
                    self.error(f"Domain d{d + 1:02d}: iofields_filename {name}: bad stream id '{f3}' "
                               f"({line.strip()}; a Fortran read error in WRF).")
                    continue
                istrm = int(sid) if sid else 0
                ok4, _ = wrf_get_fieldstr(4, ":", line, 8000)
                if not (ok1 and ok2 and ok3 and ok4):
                    continue  # WRF: "Problem reading", the line changes nothing
                if op[:1] in ("+", "-") and strm == "i" and istrm in (0, 4, 10):
                    self.error(f"Domain d{d + 1:02d}: iofields_filename {name}: input stream changes ({line.strip()}) are "
                               "not supported (CPPWRF reads wrfinput, wrflowinp and wrffdda whole).")

    def check_option_tiers(self, sections: Dict[str, Dict[str, Any]]):
        """Options below the verified tier (data/option_tiers.txt): a warning each; &cppwrf allow_unverified goes to
        [cppwrf] allow_unverified, without which the model stops on them."""
        allow = self.get_opt("cppwrf", "allow_unverified", None)
        if allow is not None and not isinstance(allow, bool):
            self.error(f"&cppwrf.allow_unverified = {allow} is not .true. or .false.")
            allow = None
        for key in self.nml.get("cppwrf", {}):
            if key != "allow_unverified":
                self.used_keys.add(("cppwrf", key))
                self.error(f"&cppwrf.{key} is not a CPPWRF option (&cppwrf has allow_unverified only).")
        if allow is not None:
            sections["cppwrf"] = {"allow_unverified": allow}
        self.tier_hits: List[Tuple[str, str, Any, str]] = []
        for row in OPTION_TIERS:
            if row["config_key"] == "domains.vortex_following":
                # the build, not a namelist value, selects vortex following (--vortex-following)
                if self.vortex_following and self._max_dom > 1:
                    then = ("runs because &cppwrf allow_unverified = .true." if allow else
                            "CPPWRF stops on it unless &cppwrf allow_unverified = .true.")
                    self.tier_hits.append(("domains", "vortex_following", "vortex following", row["tier"]))
                    self.warn(f"Vortex following (--vortex-following): verification tier {row['tier']} "
                              f"({row['note']}), not compared with a whole WRF run; {then}")
                continue
            if not row["wrf_key"]:
                continue
            vals = self.nml.get(row["wrf_group"], {}).get(row["wrf_key"], [])
            reg = REGISTRY_DEFAULTS.get(row["wrf_key"])
            n = max(1, self._max_dom) if reg and reg[2] == "max_domains" else (
                1 if reg and reg[2] == "1" else len(vals))
            for v in dict.fromkeys(str(x) if not isinstance(x, bool) else x for x in vals[:n] if x is not None):
                if not tier_value_matches(row["values"], v):
                    continue
                shown = (".true." if v else ".false.") if isinstance(v, bool) else v
                self.tier_hits.append((row["wrf_group"], row["wrf_key"], shown, row["tier"]))
                note = f" ({row['note']})" if row["note"] else ""
                then = ("runs because &cppwrf allow_unverified = .true." if allow else
                        "CPPWRF stops on it unless &cppwrf allow_unverified = .true.")
                self.warn(f"Option &{row['wrf_group']}.{row['wrf_key']} = {shown}: verification tier {row['tier']}"
                          f"{note}, not compared with a whole WRF run; {then}")

    def apply_physics_suite(self):
        """WRF setup_physics_suite: the -1 physics options take the values of physics_suite (CONUS, tropical)."""
        suite = str(self.get_opt("physics", "physics_suite", "none")).rstrip(" ").lower()  # TRIM: trailing only
        phys = self.nml.setdefault("physics", {})
        # frame/module_configure.F: every domain runs the microphysics of the highest domain, mp_physics(max_dom)
        if self._max_dom > 1 and len(phys.get("mp_physics", [])) >= self._max_dom:
            phys["mp_physics"] = [phys["mp_physics"][self._max_dom - 1]] * self._max_dom
        # share/module_check_a_mundo.F:1063-1077: every domain runs sf_urban_physics(max_dom)
        if self._max_dom > 1 and phys.get("sf_urban_physics"):
            su_vals = list(phys["sf_urban_physics"][:self._max_dom])
            if len(su_vals) < self._max_dom:
                su_vals.extend([0] * (self._max_dom - len(su_vals)))
            inner = su_vals[self._max_dom - 1]
            if any(v != inner for v in su_vals):
                self.notice("--- NOTE:   sf_urban_physics option must be identical in each domain; "
                            "----> Resetting namelist values to that defined on the inner most domain "
                            f"({su_vals} -> {inner}).")
            phys["sf_urban_physics"] = [inner] * self._max_dom
        if suite == "none":
            for key in PHYSICS_SUITES["conus"]:
                vals = phys.get(key, [])[:self._max_dom]
                if not vals or -1 in vals:  # missing: the Registry default -1 (wrf.exe stops)
                    self.error(f"WRF {key} = -1 (also the Registry default of a missing entry) needs a physics_suite "
                               "(CONUS or tropical); without one wrf.exe stops.")
            return
        if suite not in PHYSICS_SUITES:
            self.error(f"WRF physics_suite = '{suite}' is not recognized (CONUS, tropical or none).")
            return
        for key, val in PHYSICS_SUITES[suite].items():
            vals = phys.get(key)
            if not vals:  # Registry default -1
                phys[key] = [val] * self._max_dom
            else:
                phys[key] = [val if v == -1 else v for v in vals]
        self.notice(f"physics_suite = '{suite}': " + ", ".join(f"{k} = {phys[k][0]}" for k in PHYSICS_SUITES[suite]))

    def translate(self) -> Dict[str, Dict[str, Any]]:
        """Perform the translation and return INI sections dict."""
        sections: Dict[str, Dict[str, Any]] = {
            "run": {},
        }

        # 1. Determine max_dom in &domains
        max_dom_raw = self.get_dom_opt("domains", "max_dom", 0, 1)
        if not isinstance(max_dom_raw, int) or max_dom_raw < 1:
            self.error(f"WRF max_dom = {max_dom_raw} is invalid; max_dom must be >= 1.")
            max_dom = 1
        else:
            max_dom = max_dom_raw
        self._max_dom = max_dom
        self.check_entry_counts()
        self.pad_max_domains()
        self.apply_physics_suite()
        self.check_option_tiers(sections)

        # 2. Determine Case
        ideal_case = self.get_opt("ideal", "ideal_case", None)
        specified = self.get_opt("bdy_control", "specified", False)

        case_name = "real"
        if self.override_case:
            case_name = self.override_case
        elif ideal_case is not None:
            # WRF ideal_case -> the ports of WRF's ideal.exe (src/cases/wrf_ideal.cpp)
            ideal_map = {
                0: "real",
                1: "em_hill2d_x",
                2: "em_quarter_ss",
                4: "em_squall2d_x",
                5: "em_squall2d_y",
                6: "em_grav2d_x",
            }
            if ideal_case in ideal_map:
                case_name = ideal_map[ideal_case]
            else:
                self.error(f"WRF ideal_case = {ideal_case} has no direct CPPWRF equivalent.")
                case_name = f"ideal_{ideal_case}"
        elif specified:
            case_name = "real"
        else:
            dir_name = os.path.basename(os.path.dirname(self.namelist_path)).lower() if self.namelist_path else ""
            if "hill" in dir_name:
                case_name = "em_hill2d_x"
            elif "qss" in dir_name or "quarter" in dir_name:
                case_name = "em_quarter_ss"
            elif "squall" in dir_name:
                case_name = "em_squall2d_y" if dir_name.endswith("_y") else "em_squall2d_x"
            elif "straka" in dir_name or "grav" in dir_name:
                case_name = "em_grav2d_x"
            else:  # a real case has specified = .true. (WRF's lateral boundaries need one condition per side)
                self.error("WRF case not identified: no ideal_case, specified = .false. and an unknown directory "
                           "name; pass --case.")
                case_name = None

        if case_name is None:
            case_name = "real"
        elif case_name == "real" and not specified:
            # domain 1 then has no condition on any side (open and periodic sides are errors below): wrf.exe stops
            # with "Error in boundary condition specification" (share/module_bc.F boundary_condition_check)
            self.error("WRF specified = .false. in a real case is not supported: WRF stops without a lateral "
                       "boundary condition on domain 1.")
        sections["run"]["case"] = case_name
        if case_name.startswith("em_"):
            # ideal.exe and wrf.exe date the files with the namelist's start_* (Registry defaults
            # 1993-03-13_12:00:00; WRF's test/em_* namelists have 0001-01-01_00:00:00)
            try:
                t0 = self.domain_date("start", 0)
                sections["run"]["start_date"] = f"{t0.year:04d}-{t0:%m-%d_%H:%M:%S}"
            except ValueError as e:
                self.error(f"WRF start date of domain 1 is invalid: {e}")

        # 3. Determine run_time
        run_days = self.get_opt("time_control", "run_days", 0)
        run_hours = self.get_opt("time_control", "run_hours", 0)
        run_minutes = self.get_opt("time_control", "run_minutes", 0)
        run_seconds = self.get_opt("time_control", "run_seconds", 0)
        total_s = (run_days * 86400) + (run_hours * 3600) + (run_minutes * 60) + run_seconds

        if total_s <= 0:
            # set_timekeeping: stopTime = end_*(1) without run_*; a component the namelist leaves out is the Registry
            # default (start 1993-03-13_12:00:00, end 1993-03-14_12:00:00)
            try:
                total_s = int((self.domain_date("end", 0) - self.domain_date("start", 0)).total_seconds())
            except Exception as e:
                self.error(f"Could not compute run duration from start/end dates: {e}")
                total_s = 3600

        if total_s <= 0:
            self.error(f"WRF run length {total_s} s (run_* or end_* - start_* of domain 1) is not positive.")
        sections["run"]["run_time"] = total_s

        # 4. Physics Options (evaluated early to determine physics suite activity)
        mp_physics = self.get_opt("physics", "mp_physics", 0)
        sf_sfclay = self.get_opt("physics", "sf_sfclay_physics", 0)
        sf_surface = self.get_opt("physics", "sf_surface_physics", 0)
        bl_pbl = self.get_opt("physics", "bl_pbl_physics", 0)
        cu_physics = self.get_opt("physics", "cu_physics", 0)
        ra_lw = self.get_opt("physics", "ra_lw_physics", 0)
        ra_sw = self.get_opt("physics", "ra_sw_physics", 0)
        radt = self.get_opt("physics", "radt", 0)
        bldt = self.get_opt("physics", "bldt", 0)
        cudt = self.get_opt("physics", "cudt", 0)
        # wif_input_opt (registry.new3d_wif): 1 allocates input-only (i1) climatology fields; 2 (package
        # use_wif_input_bc) adds the scalar QNBCA and QNBCA2D (history, restart, nest, boundary) for any mp_physics
        wif = self.get_opt("domains", "wif_input_opt", 0)
        if wif == 2:
            self.error("WRF wif_input_opt = 2 (black-carbon aerosols QNBCA, QNBCA2D with frc_urb2d) is not "
                       "supported by CPPWRF.")
        elif wif not in (0, 1):
            self.error(f"WRF wif_input_opt = {wif} is not a WRF value (0, 1 or 2).")
        elif wif == 1 and mp_physics != 28:
            self.notice("Option &domains.wif_input_opt = 1: no effect on wrf.exe without mp_physics = 28.")

        has_physics_suite = (sf_sfclay != 0 or sf_surface != 0 or bl_pbl != 0 or
                             cu_physics != 0 or ra_lw != 0 or ra_sw != 0)
        # the column physics suite (surface layer, LSM, PBL, cumulus, radiation) runs in real-data cases only
        if case_name != "real" and has_physics_suite:
            self.error("WRF sf_sfclay_physics / sf_surface_physics / bl_pbl_physics / cu_physics / ra_lw_physics / "
                       "ra_sw_physics in an ideal case are not supported (CPPWRF runs them in real-data cases only).")

        # WRF tiles (frame/module_tiles.F set_tiles2) that split the i rows change WRF's results: row-coupled schemes
        # (Tiedtke's icum test) and the libmvec lanes of vectorised loops run over its..ite of a tile. CPPWRF gives
        # WRF's single-tile result, so tilings with more than one tile in x are errors; tiles in y are equivalent.
        numtiles = self.get_opt("domains", "numtiles", 1)
        numtiles_inc = max(self.get_opt("domains", "numtiles_inc", 0), 1)
        tile_sz_x = self.get_opt("domains", "tile_sz_x", 0)
        tile_sz_y = self.get_opt("domains", "tile_sz_y", 0)
        tile_strategy = self.get_opt("domains", "tile_strategy", 0)
        for d in range(self._max_dom):
            e_we = self.get_dom_opt("domains", "e_we", d, 0)
            e_sn = self.get_dom_opt("domains", "e_sn", d, 0)
            nt, ntx, nty = numtiles, self.get_opt("domains", "numtiles_x", 0), self.get_opt("domains", "numtiles_y", 0)
            strategy = tile_strategy
            if strategy == 0:  # TILE_NONE: 1-D in y unless there are more tiles than rows
                strategy = 2
                if e_sn > 0 and nt > e_sn and ntx == 0 and nty == 0:
                    ntx, nty = 1, e_sn
                    while ntx * numtiles_inc * nty < nt:
                        ntx += 1
                    ntx, strategy = ntx * numtiles_inc, 3
            if tile_sz_x >= 1 and tile_sz_y >= 1:
                ntx = -(-e_we // tile_sz_x) if e_we > 0 else 2
            elif ntx >= 1 or nty >= 1:
                if ntx < 1:
                    ntx = nt // nty
            elif strategy == 1:  # TILE_X
                ntx = nt
            elif strategy == 3:  # TILE_XY: least_aspect
                ntx, mini = nt, 2 * nt
                for y in range(1, nt + 1):
                    if nt % y == 0 and abs(y - nt // y) < mini:
                        mini, ntx = abs(y - nt // y), nt // y
            else:
                ntx = 1
            if ntx > 1:
                self.error(f"WRF tiling with {ntx} tiles in x on domain {d + 1} (numtiles / numtiles_x / tile_sz_x / "
                           "tile_strategy) is not supported: WRF's results depend on the tiles' i ranges, CPPWRF "
                           "matches WRF with one tile in x.")
                break

        # 5. Real Data Section [real]
        if case_name == "real":
            # domain 1 of a real case has specified boundaries on all sides; WRF's channel setup (specified +
            # periodic_x) is not ported, and open or symmetric sides with specified are fatal in WRF (module_bc)
            for key in ("periodic_x", "periodic_y", "open_xs", "open_xe", "open_ys", "open_ye", "symmetric_xs",
                        "symmetric_xe", "symmetric_ys", "symmetric_ye"):
                if self.get_opt("bdy_control", key, False):
                    self.error(f"WRF {key} = .true. in a real case is not supported (specified boundaries only).")
            sections["real"] = {}
            r_dir = self.real_dir
            if not r_dir:
                r_dir = os.path.dirname(self.namelist_path) if self.namelist_path else "."
            r_dir_abs = os.path.abspath(os.path.expanduser(r_dir))
            self._real_nml = os.path.join(r_dir_abs, "namelist.input")
            wrf_runs = os.environ.get("CPPWRF_WRF_RUNS")
            if wrf_runs:
                wrf_runs_abs = os.path.abspath(os.path.expanduser(wrf_runs))
                if r_dir_abs == wrf_runs_abs:
                    sections["real"]["dir"] = "${CPPWRF_WRF_RUNS}"
                elif r_dir_abs.startswith(wrf_runs_abs + os.sep):
                    rel = os.path.relpath(r_dir_abs, wrf_runs_abs)
                    sections["real"]["dir"] = f"${{CPPWRF_WRF_RUNS}}/{rel}"
                else:
                    sections["real"]["dir"] = r_dir_abs
            else:
                sections["real"]["dir"] = r_dir_abs

            # namelist values that wrf.exe checks against the input file (start_em.F, input_wrf.F: fatal
            # when they differ); the model makes the same checks. dx / dy (Registry default 200) are also the
            # grid spacing wrf.exe integrates with (grid%dx), not the file's DX / DY
            sections["real"]["p_top_requested"] = self.get_opt("domains", "p_top_requested", 5000.0)
            sections["real"]["iso_temp"] = self.get_opt("dynamics", "iso_temp", 200.0)
            for k in ("dx", "dy"):
                sections["real"][k] = self.get_opt("domains", k, 200.0)
            # input_wrf.F: the grid dimensions (Registry defaults 32, 32, 31) and num_land_cat (21) must equal the
            # input's (fatal otherwise); nests get their own entries below
            for k in ("e_we", "e_sn", "e_vert"):
                sections["real"][k] = self.get_dom_opt("domains", k, 0, REGISTRY_DEFAULTS[k][1], fallback_d0=False)
            sections["real"]["num_land_cat"] = self.get_opt("physics", "num_land_cat", 21)

            # In configs/real_p1..p4 and nested configs, wrfinput/wrfbdy are written explicitly
            if self.explicit_files or has_physics_suite or max_dom > 1:
                sections["real"]["wrfinput"] = "wrfinput_d01"
                sections["real"]["wrfbdy"] = "wrfbdy_d01"

        # 6. Domain Dimensions & Boundary Conditions [domain] (ideal cases)
        if case_name != "real":
            sections["domain"] = {}
            em = case_name.startswith("em_")
            # missing keys: WRF's Registry defaults for the em_* cases (e_we = e_sn = 32, e_vert = 31,
            # dx = dy = 200 m, ztop = 15 km); the analytic cases keep CPPWRF's own
            e_we = self.get_opt("domains", "e_we", 32 if em else 100)
            e_sn = self.get_opt("domains", "e_sn", 32 if em else 3)
            e_vert = self.get_opt("domains", "e_vert", 31 if em else 41)
            s_we = self.get_opt("domains", "s_we", 1)
            s_sn = self.get_opt("domains", "s_sn", 1)
            s_vert = self.get_opt("domains", "s_vert", 1)

            nx = e_we - s_we
            nz = e_vert - s_vert
            ny = 1 if (e_sn - s_sn <= 2) else (e_sn - s_sn)

            sections["domain"]["nx"] = nx
            sections["domain"]["ny"] = ny
            sections["domain"]["nz"] = nz

            dx = self.get_opt("domains", "dx", 200.0 if em else 1000.0)
            dy = self.get_opt("domains", "dy", 200.0 if em else dx)
            sections["domain"]["dx"] = dx
            if ny > 1 or em:
                sections["domain"]["dy"] = dy

            ztop = self.get_opt("domains", "ztop", 15000.0 if em else None)
            if ztop is not None:
                sections["domain"]["ztop"] = ztop

            p_top = self.get_opt("domains", "p_top_requested", self.get_opt("domains", "p_top", None))
            if p_top is not None:
                sections["domain"]["p_top"] = p_top

            def lateral_bc(d):
                """share/module_bc.F: exactly one condition per side (all .false. by default, else fatal);
                CPPWRF has one condition per direction (periodic or open)."""
                if not em:  # CPPWRF's analytic cases: periodic unless set
                    if self.get_opt("bdy_control", f"periodic_{d}", True):
                        return "periodic"
                    if self.get_opt("bdy_control", f"symmetric_{d}s", False):
                        return "symmetric"
                    return "open" if self.get_opt("bdy_control", f"open_{d}s", False) else None
                kinds = []
                for side in ("s", "e"):
                    on = [k for k, key in (("periodic", f"periodic_{d}"), ("symmetric", f"symmetric_{d}{side}"),
                                           ("open", f"open_{d}{side}"), ("specified", "specified"),
                                           ("nested", "nested"))
                          if self.get_opt("bdy_control", key, False)]
                    if len(on) != 1:
                        self.error(f"WRF needs exactly one lateral boundary condition on the {d}{side} side "
                                   f"(got {', '.join(on) or 'none'}).")
                        return None
                    kinds.append(on[0])
                if kinds[0] != kinds[1]:
                    self.error(f"WRF lateral boundaries {kinds[0]}_{d}s / {kinds[1]}_{d}e are not supported "
                               f"(CPPWRF has one condition per direction).")
                    return None
                if kinds[0] in ("specified", "nested"):
                    self.error(f"WRF {kinds[0]} lateral boundaries are not supported in ideal cases.")
                    return None
                return kinds[0]

            bcx = lateral_bc("x")
            if bcx is not None:
                sections["domain"]["bc_x"] = bcx  # open: BC::Open, symmetric: BC::Symmetric (src/cases/model.cpp)

            bcy = lateral_bc("y")
            if (ny > 1 or "bc_x" in sections["domain"]) and bcy is not None:
                sections["domain"]["bc_y"] = bcy

        # 7. Ideal Case Def Section [case]
        if case_name.startswith("em_"):
            # ideal.exe reads input_sounding from the run directory, i.e. next to namelist.input
            nml_dir = os.path.dirname(self.namelist_path) if self.namelist_path else "."
            snd = os.path.join(os.path.abspath(nml_dir), "input_sounding")
            sections["case"] = {"sounding_file": snd}
            # symmetric walls need zero normal wind there: with a wind across them WRF keeps the wall value of
            # the normal velocity while muu changes sign at the wall, and its solution breaks down (the model
            # checks the interpolated wall winds; here any nonzero u / v of the sounding)
            dom = sections.get("domain", {})
            cols = [c for c, bc in ((3, dom.get("bc_x")), (4, dom.get("bc_y") if dom.get("ny", 1) > 1 else None))
                    if bc == "symmetric"]
            if cols and os.path.exists(snd):
                rows = [l.split() for l in open(snd).read().splitlines()[1:]]
                for c in cols:
                    if any(len(r) > c and float(r[c]) != 0.0 for r in rows):
                        self.error(f"WRF symmetric_{'x' if c == 3 else 'y'}s/{'x' if c == 3 else 'y'}e with a "
                                   f"nonzero input_sounding {'u' if c == 3 else 'v'}: a wind across the walls is "
                                   f"not supported (WRF's solution breaks down).")
        elif case_name == "straka":
            sections["case"] = {
                "xc": 25550,
            }

        # 8. Time Section [time]
        sections["time"] = {}
        time_step = self.get_opt("domains", "time_step", -1)
        if time_step == -1:  # check_a_mundo: "time_step must be set to a positive integer" (Registry default -1)
            self.error("WRF time_step is not set (Registry default -1): wrf.exe stops.")
            time_step = 60
        dt = float(time_step)
        num = self.get_opt("domains", "time_step_fract_num", 0)
        den = self.get_opt("domains", "time_step_fract_den", 1)
        adaptive = bool(self.get_opt("domains", "use_adaptive_time_step", False))
        if not adaptive and dt <= 0 and not (num and den and den > 0 and num > 0):
            # check_a_mundo rejects -1 only; with a time step of 0 (or below) WRF's clock does not advance
            self.error(f"WRF time_step = {time_step} without use_adaptive_time_step: the time step must be positive.")
            dt = 60.0
        if den and den > 0 and num and not adaptive:
            self.error("WRF time_step_fract_num/den (fractional time step) is not supported: WRF's boundary "
                       "time dtbc is a running sum of dt, not verified for a non-integer dt.")
            dt += float(num) / float(den)
        if adaptive:
            # start_em replaces time_step by starting_time_step (NINT(4 * MIN(dx, dy) / 1000) when -1; dx, dy:
            # Registry 200 m) and adapt_timestep's first call takes starting_time_step / starting_time_step_den,
            # limited by max_time_step and then min_time_step (NINT(8 resp. 3 * MIN(dx, dy) / 1000) when -1). The
            # model computes the same from [time]; time.dt is that first time step (time_step = 0 in WRF's namelists)
            dxy = min(float(self.get_opt("domains", "dx", 200.0)), float(self.get_opt("domains", "dy", 200.0)))

            def step(key, factor):
                n = self.get_opt("domains", key, -1)
                if n == -1:
                    n = int(math.floor(factor * dxy / 1000 + 0.5))
                d = self.get_opt("domains", key + "_den", 0)
                if d < 0:  # the interval Sn / Sd of a negative denominator is not verified
                    self.error(f"WRF {key}_den = {d} is not supported (a negative denominator).")
                    d = 0
                return float(n) / float(d) if d else float(n)
            # adapt_timestep rounds the starting time step to 1/100 s (NINT(dt * 100) / 100) before the max_time_step
            # and min_time_step limits
            start = step("starting_time_step", 4)
            y = abs(start) * 100
            start = math.copysign(math.floor(y) + (1 if y - math.floor(y) >= 0.5 else 0), start) / 100
            dt = max(min(start, step("max_time_step", 8)), step("min_time_step", 3))
            if dt <= 0:
                self.error("WRF use_adaptive_time_step: the starting time step is not positive.")
                dt = 60.0
        sections["time"]["dt"] = int(dt) if dt.is_integer() else dt
        if adaptive:
            self.translate_adaptive(sections, case_name, total_s)
        # start_em.F: d01 of a real-data run (map_proj /= 0) with dt / dx [s/km] above reasonable_time_step_ratio
        # stops with "Time step too large" (not with the adaptive time step)
        if case_name == "real" and not adaptive:
            dx_km = min(float(self.get_opt("domains", "dx", 200.0)), float(self.get_opt("domains", "dy", 200.0))) / 1000.
            ratio = float(self.get_opt("domains", "reasonable_time_step_ratio", 6.0))
            if dx_km > 0 and dt / dx_km > ratio:
                self.error(f"WRF stops with 'Time step too large': time_step / dx = {dt / dx_km:g} s/km is above "
                           f"reasonable_time_step_ratio = {ratio:g}.")

        tss =self.get_opt("dynamics", "time_step_sound", 0)
        if tss and tss > 0 and not adaptive:  # start_em sets time_step_sound = 0 with the adaptive time step
            sections["time"]["time_step_sound"] = tss

        # 9. Dynamics Section [dyn]
        sections["dyn"] = {}
        khdif = self.get_opt("dynamics", "khdif", 0.0)
        kvdif = self.get_opt("dynamics", "kvdif", 0.0)
        sections["dyn"]["khdif"] = int(khdif) if isinstance(khdif, (int, float)) and float(khdif).is_integer() else khdif
        sections["dyn"]["kvdif"] = int(kvdif) if isinstance(kvdif, (int, float)) and float(kvdif).is_integer() else kvdif
        gwd_vals = [self.get_dom_opt("dynamics", "gwd_opt", d, 0) for d in range(max(1, self._max_dom))]
        gwd_active = [d for d, v in enumerate(gwd_vals) if v != 0]
        gdx_vals = self.get_opt_list("dynamics", "gwd_dx_factor")[:max(1, self._max_dom)]
        gnh_vals = self.get_opt_list("dynamics", "gwd_if_nonhyd")[:max(1, self._max_dom)]
        if gwd_vals[0] == 1:  # GWDO in the PBL driver (needs CON, OA1-4, OL1-4, ELVMAX in wrfinput)
            sections["dyn"]["gwd_opt"] = 1
            gdx = gdx_vals[0] if gdx_vals else 2.0
            if gdx != 2.0:
                sections["dyn"]["gwd_dx_factor"] = gdx
            gnh = gnh_vals[0] if gnh_vals else True
            if not gnh:
                sections["dyn"]["gwd_if_nonhyd"] = False
        for key, vals, dflt in (("gwd_dx_factor", gdx_vals, 2.0), ("gwd_if_nonhyd", gnh_vals, True)):
            if not vals:
                continue
            if not gwd_active:
                if any(not _same_value(v, dflt) for v in vals):
                    self.notice(f"Option &dynamics.{key} = {vals}: no effect with gwd_opt = 0.")
            else:
                active_vals = [vals[d] if d < len(vals) else dflt for d in gwd_active]
                if len(set(active_vals)) > 1:
                    self.error(f"WRF {key} = {vals}: CPPWRF uses one value for all domains with gwd_opt /= 0.")

        w_damping = self.get_opt("dynamics", "w_damping", 0)
        if w_damping not in (0, 1):
            self.error(f"WRF w_damping = {w_damping} is not supported; CPPWRF supports 0 and 1.")
        elif w_damping != 0:
            sections["dyn"]["w_damping"] = w_damping

        if self.has_opt("dynamics", "w_crit_cfl"):
            w_crit_cfl = self.get_opt("dynamics", "w_crit_cfl", 1.0)
            if float(w_crit_cfl) <= 0.0:
                self.error(f"WRF w_crit_cfl = {w_crit_cfl} must be > 0.")
            elif float(w_crit_cfl) != 1.0:
                sections["dyn"]["w_crit_cfl"] = w_crit_cfl

        # WRF v4.8.0 Registry default damp_opt = 3 (w Rayleigh damping, zdamp 5000, dampcoef 0.2); the
        # model's default is 0, so a namelist without damp_opt must still produce damp_opt = 3
        damp_opt = self.get_opt("dynamics", "damp_opt", 3)
        if damp_opt != 0:
            sections["dyn"]["damp_opt"] = damp_opt
            if damp_opt not in SUPPORTED_OPTIONS["damp_opt"]:
                self.error(f"WRF damp_opt = {damp_opt} is not supported; CPPWRF supports damp_opt 0, 1, 2 and 3.")
            zdamp = self.get_opt("dynamics", "zdamp", 5000.0)
            dampcoef = self.get_opt("dynamics", "dampcoef", 0.2)
            sections["dyn"]["zdamp"] = int(zdamp) if float(zdamp).is_integer() else zdamp
            ztop_nl = self.get_opt("domains", "ztop", 15000.0 if case_name != "real" else None)
            if damp_opt == 2 and ztop_nl is not None and float(zdamp) >= float(ztop_nl):
                # Only damp_opt = 2 (rk_rayleigh_damp, dyn_em/module_big_step_utilities_em.F:5940-6075) has
                # unguarded DO WHILE( z >= (ztop-zdamp) ) loops that read out of bounds; damp_opt = 1 and 3 are bounded
                self.error(f"WRF damp_opt = 2 with zdamp = {zdamp} >= ztop = {ztop_nl} is not supported "
                           "(WRF rk_rayleigh_damp reads out of bounds and crashes).")
            sections["dyn"]["dampcoef"] = dampcoef
        elif case_name in ("hill2d",):
            sections["dyn"]["damp_opt"] = 0

        # WRF Registry default diff_opt = km_opt = -1: wrf.exe stops ("Both km_opt and diff_opt need to
        # be set in the namelist.input file", share/module_check_a_mundo.F)
        if self.get_opt("dynamics", "diff_opt", -1) == -1 or self.get_opt("dynamics", "km_opt", -1) == -1:
            self.error("WRF diff_opt and km_opt must both be set for domain 1: wrf.exe stops (\"Both km_opt and "
                       "diff_opt need to be set in the namelist.input file\", share/module_check_a_mundo.F).")
        diff_opt = self.get_opt("dynamics", "diff_opt", 0)
        if diff_opt == 0 and (float(khdif) != 0.0 or float(kvdif) != 0.0):
            sections["dyn"]["diff_opt"] = 0  # WRF: no diffusion; CPPWRF's default with khdif/kvdif is 1
        if diff_opt != 0:
            sections["dyn"]["diff_opt"] = diff_opt
            if diff_opt not in SUPPORTED_OPTIONS["diff_opt"]:
                self.error(f"WRF diff_opt = {diff_opt} is not supported; CPPWRF supports diff_opt 0, 1 and 2.")

        km_opt = self.get_opt("dynamics", "km_opt", 1)
        if km_opt == 0 and diff_opt != 0:
            # calculate_km_kh (module_diffusion_em.F) runs with diff_opt 1 / 2: km_opt 0 is its CASE DEFAULT
            self.error("WRF km_opt = 0 with diff_opt /= 0 stops wrf.exe ('Please choose diffusion coefficient scheme').")
        if (diff_opt != 0 or km_opt != 1) and km_opt is not None:
            if km_opt not in (0, 1):
                sections["dyn"]["km_opt"] = km_opt
            if km_opt not in SUPPORTED_OPTIONS["km_opt"] and km_opt != 0:
                self.error(f"WRF km_opt = {km_opt} is not supported; CPPWRF supports km_opt "
                           + ", ".join(str(k) for k in sorted(SUPPORTED_OPTIONS["km_opt"])) + ".")

        c_s = self.get_opt("dynamics", "c_s", None)
        if c_s is not None and (km_opt in (3, 4) or float(c_s) != 0.25):
            sections["dyn"]["c_s"] = c_s

        c_k = self.get_opt("dynamics", "c_k", None)
        if c_k is not None and (km_opt == 2 or float(c_k) != 0.15):
            sections["dyn"]["c_k"] = c_k

        for key in ("mix_isotropic", "mix_upper_bound"):
            if self.has_opt("dynamics", key):
                val = self.get_opt("dynamics", key, None)
                if key == "mix_isotropic" and val not in (0, 1):
                    self.error(f"WRF mix_isotropic = {val} is not supported; CPPWRF supports 0 and 1.")
                elif key == "mix_upper_bound" and float(val) <= 0.0:
                    self.error(f"WRF mix_upper_bound = {val} must be > 0.")
                elif diff_opt != 0 or (key == "mix_isotropic" and val != 0) or (key == "mix_upper_bound" and float(val) != 0.1):
                    sections["dyn"][key] = val

        if self.has_opt("dynamics", "mix_full_fields"):
            mix_ff = self.get_opt("dynamics", "mix_full_fields", False)
            if bool(mix_ff):
                sections["dyn"]["mix_full_fields"] = True

        for tke_key, def_v in (("tke_drag_coefficient", 0.0), ("tke_heat_flux", 0.0), ("tke_upper_bound", 1000.0)):
            if self.has_opt("dynamics", tke_key):
                val = self.get_opt("dynamics", tke_key, def_v)
                if tke_key == "tke_upper_bound" and float(val) <= 0.0:
                    self.error(f"WRF tke_upper_bound = {val} must be > 0.")
                elif float(val) != def_v:
                    sections["dyn"][tke_key] = val

        for mix_off_key in ("moist_mix2_off", "scalar_mix2_off", "tke_mix2_off",
                            "moist_mix6_off", "scalar_mix6_off", "tke_mix6_off"):
            if self.has_opt("dynamics", mix_off_key):
                val = self.get_opt("dynamics", mix_off_key, False)
                if bool(val):
                    sections["dyn"][mix_off_key] = True

        diff_6th_opt = self.get_opt("dynamics", "diff_6th_opt", 0)
        if diff_6th_opt not in (0, 1, 2):
            self.error(f"WRF diff_6th_opt = {diff_6th_opt} is not supported; CPPWRF supports 0, 1, and 2.")
        elif diff_6th_opt != 0:
            sections["dyn"]["diff_6th_opt"] = diff_6th_opt
            diff_6th_factor = self.get_opt("dynamics", "diff_6th_factor", 0.12)
            if float(diff_6th_factor) <= 0.0:
                self.error(f"WRF diff_6th_factor = {diff_6th_factor} must be > 0.")
            sections["dyn"]["diff_6th_factor"] = diff_6th_factor

        moist_adv_opt = self.get_opt("dynamics", "moist_adv_opt", 1)
        if moist_adv_opt not in ADV_OPTS:
            self.error(f"WRF moist_adv_opt = {moist_adv_opt} is not supported; {ADV_OPTS_TEXT}")
        elif moist_adv_opt is not None and case_name != "hill2d":
            sections["dyn"]["moist_adv_opt"] = moist_adv_opt

        # momentum_adv_opt: 1 standard, 3 WENO (module_em.F rk_tendency: advect_weno_u/v/w on the last RK stage)
        momentum_adv_opt = self.get_opt("dynamics", "momentum_adv_opt", 1)
        if momentum_adv_opt not in (1, 3):
            self.error(f"WRF momentum_adv_opt = {momentum_adv_opt} is not supported; CPPWRF supports 1 (standard) "
                       "and 3 (WENO).")
        elif momentum_adv_opt == 3:
            sections["dyn"]["momentum_adv_opt"] = 3

        # scalar_adv_opt (Registry default 1, the model's default): WRF applies it in every run, also without physics
        # (3 / 4 switch the theta flux of the last RK stage to WENO, module_em.F rk_tendency)
        scalar_adv_opt = self.get_opt("dynamics", "scalar_adv_opt", 1)
        if scalar_adv_opt not in ADV_OPTS:
            self.error(f"WRF scalar_adv_opt = {scalar_adv_opt} is not supported; {ADV_OPTS_TEXT}")
        elif has_physics_suite or scalar_adv_opt != 1:
            sections["dyn"]["scalar_adv_opt"] = scalar_adv_opt

        # WRF's prandtl is the constant 1./3. of module_model_constants.F, not a namelist option (an
        # &dynamics prandtl is rejected with the other options WRF does not have, below)
        if case_name in ("straka", "quarter_ss"):
            sections["dyn"]["pr_inv"] = 3.0

        top_lid = self.get_opt("dynamics", "top_lid", False)
        if top_lid or case_name in ("quarter_ss",):
            sections["dyn"]["top_lid"] = top_lid

        h_adv = self.get_opt("dynamics", "h_mom_adv_order", 5)
        if h_adv != 5 or case_name in ("quarter_ss",):
            sections["dyn"]["h_adv_order"] = h_adv
            if h_adv not in SUPPORTED_OPTIONS["h_adv_order"]:
                self.error(f"WRF h_mom_adv_order = {h_adv} is not supported (5 or 6 only).")
        # Registry: h_sca_adv_order defaults to 5 whatever h_mom_adv_order is
        h_sca = self.get_opt("dynamics", "h_sca_adv_order", 5)
        if h_sca != h_adv:
            self.error(f"WRF h_sca_adv_order = {h_sca} differs from h_mom_adv_order = {h_adv}; "
                       "CPPWRF uses a single horizontal advection order (h_adv_order).")

        v_adv = self.get_opt("dynamics", "v_mom_adv_order", 3)
        if v_adv != 3 or case_name in ("quarter_ss",):
            sections["dyn"]["v_adv_order"] = v_adv
            if v_adv not in SUPPORTED_OPTIONS["v_adv_order"]:
                self.error(f"WRF v_mom_adv_order = {v_adv} is not supported (3 or 4 only).")
        # Registry: v_sca_adv_order defaults to 3 whatever v_mom_adv_order is
        v_sca = self.get_opt("dynamics", "v_sca_adv_order", 3)
        if v_sca != v_adv:
            self.error(f"WRF v_sca_adv_order = {v_sca} differs from v_mom_adv_order = {v_adv}; "
                       "CPPWRF uses a single vertical advection order (v_adv_order).")
        # module_advect_em.F advect_scalar_mono: "h_order not known" / "v_order not known" (wrf_error_fatal) for other
        # orders than h_sca_adv_order 5 and v_sca_adv_order 3 or 5 (CPPWRF has 3 and 4)
        for d in range(max_dom):
            mono = [k for k in ("moist_adv_opt", "scalar_adv_opt", "tke_adv_opt")
                    if self.get_dom_opt("dynamics", k, d, 0 if k == "scalar_adv_opt" else 1) == 2]
            if mono and (h_sca != 5 or v_sca != 3):
                self.error(f"WRF {mono[0]} = 2 (monotonic) needs h_sca_adv_order = 5 and v_sca_adv_order = 3 "
                           f"(domain {d + 1}; WRF's advect_scalar_mono stops with other orders).")

        for ac_key, def_v in (("epssm", 0.1), ("smdiv", 0.1), ("emdiv", 0.01)):
            if self.has_opt("dynamics", ac_key):
                val = self.get_opt("dynamics", ac_key, def_v)
                if float(val) != def_v:
                    sections["dyn"][ac_key] = val

        if self.has_opt("dynamics", "etac"):
            etac = self.get_opt("dynamics", "etac", 0.2)
            if float(etac) <= 0.0 or float(etac) >= 1.0:
                self.error(f"WRF etac = {etac} must satisfy 0 < etac < 1.")
            elif float(etac) != 0.2:
                sections["dyn"]["etac"] = etac

        if case_name == "real":
            # Registry default 2; input_wrf.F stops when it differs from the input's HYBRID_OPT
            hybrid_opt = self.get_opt("dynamics", "hybrid_opt", 2)
            if hybrid_opt not in (0, 1, 2):
                self.error(f"WRF hybrid_opt = {hybrid_opt} is not supported; CPPWRF supports 0, 1, and 2.")
            sections["dyn"]["hybrid_opt"] = hybrid_opt
        elif self.has_opt("dynamics", "hybrid_opt"):
            hybrid_opt = self.get_opt("dynamics", "hybrid_opt", 0)
            if hybrid_opt not in (0, 1, 2):
                self.error(f"WRF hybrid_opt = {hybrid_opt} is not supported; CPPWRF supports 0, 1, and 2.")
            elif case_name != "real":
                # always written: the ideal cases default to hybrid_opt = 2 (WRF Registry), so a
                # namelist hybrid_opt = 0 must reach the model
                sections["dyn"]["hybrid_opt"] = hybrid_opt

        # hypsometric_opt is a &domains option (Registry.EM_COMMON, default 2). Real cases use the namelist value
        # (default 2); share/input_wrf.F:1032-1040 forces ideal cases to 1 regardless of the namelist setting
        if self.has_opt("domains", "hypsometric_opt"):
            hypso = self.get_opt("domains", "hypsometric_opt", 2)
            if case_name != "real":
                if hypso != 1:
                    self.notice("NOTE:  Ideal cases always use hypsometric_opt=1, regardless of namelist setting")
            elif hypso not in (1, 2):
                self.error(f"WRF hypsometric_opt = {hypso} is not supported; CPPWRF supports 1 and 2.")
            elif hypso != 2:
                sections["dyn"]["hypsometric_opt"] = hypso

        # WRF 4.8 options without a CPPWRF implementation
        if any(self.get_opt_list("time_control", "iau")[:max(1, self._max_dom)]):  # max_domains options
            self.error("WRF iau (incremental analysis update) is not supported.")
        if any(self.get_opt_list("physics", "dyn_lightning_option")[:max(1, self._max_dom)]):
            self.error("WRF dyn_lightning_option is not supported.")

        # Validate core numerical assumptions
        non_hydro = self.get_opt("dynamics", "non_hydrostatic", True)
        if not non_hydro:
            self.error("WRF non_hydrostatic = .false. is unsupported; CPPWRF is strictly non-hydrostatic.")

        rk_ord = self.get_opt("dynamics", "rk_ord", 3)
        if rk_ord != 3:
            self.error(f"WRF rk_ord = {rk_ord} is unsupported; CPPWRF strictly uses 3rd-order Runge-Kutta (RK3).")

        use_thm = self.get_opt("dynamics", "use_theta_m", 1)
        # WRF tests use_theta_m == 1 in most places and /= 0 in start_em (2 would mix both): only 1 is ported
        if use_thm != 1:
            self.error(f"WRF use_theta_m = {use_thm} is not supported; CPPWRF requires use_theta_m = 1.")

        gwd_opt = self.get_opt("dynamics", "gwd_opt", 0)
        if gwd_opt not in (0, 1):
            self.error(f"WRF gwd_opt = {gwd_opt} is not supported; CPPWRF supports 0 and 1 (GWDO).")
        for d in range(1, self._max_dom):  # module_check_a_mundo.F: a nest has domain 1's gwd_opt or 0
            gwd_d = self.get_dom_opt("dynamics", "gwd_opt", d, 0)
            if gwd_d != gwd_opt and gwd_d != 0:
                self.error(f"WRF gwd_opt must be equal for all domains (or = zero): domain {d + 1} has gwd_opt = "
                           f"{gwd_d}, domain 1 {gwd_opt}.")

        tke_adv = self.get_opt("dynamics", "tke_adv_opt", None)
        if tke_adv is not None:
            if tke_adv not in ADV_OPTS:
                self.error(f"WRF tke_adv_opt = {tke_adv} is not supported; {ADV_OPTS_TEXT}")
            elif km_opt == 2 or tke_adv != 1:
                sections["dyn"]["tke_adv_opt"] = tke_adv

        # 10. Moisture Species [moist]
        if case_name == "real":
            sections["moist"] = {}
            if mp_physics == 8:  # Thompson: two-moment ice and rain (QNICE, QNRAIN)
                sections["moist"]["species"] = "qv,qc,qr,qi,qs,qg,qni,qnr"
            elif mp_physics == 28:  # Registry package thompsonaero: scalar qni, qnr, qnc, qnwfa, qnifa, qnbca
                sections["moist"]["species"] = "qv,qc,qr,qi,qs,qg,qni,qnr,qnc,qnwfa,qnifa,qnbca"
            elif mp_physics == 10:  # Registry package morr_two_moment: scalar qni, qns, qnr, qng
                sections["moist"]["species"] = "qv,qc,qr,qi,qs,qg,qni,qns,qnr,qng"
            elif mp_physics == 50:  # Registry package p3_1category: scalar qni, qnr, qir, qib
                sections["moist"]["species"] = "qv,qc,qr,qi,qni,qnr,qir,qib"
            elif mp_physics == 51:  # Registry package p3_1category_nc: scalar qnc, qni, qnr, qir, qib
                sections["moist"]["species"] = "qv,qc,qr,qi,qnc,qni,qnr,qir,qib"
            elif mp_physics == 16:  # Registry package wdm6scheme: moist qv, qc, qr, qi, qs, qg; scalar qnn, qnc, qnr
                sections["moist"]["species"] = "qv,qc,qr,qi,qs,qg,qnn,qnc,qnr"
            elif mp_physics == 14:  # Registry package wdm5scheme: moist qv, qc, qr, qi, qs; scalar qnn, qnc, qnr
                sections["moist"]["species"] = "qv,qc,qr,qi,qs,qnn,qnc,qnr"
            elif mp_physics in (17, 18):  # Registry packages nssl_2mom, nssl2mconc, nssl_hail, nssl_ccn_opt,
                # nssl_hailvol: moist qh, scalars qndrop, qnr, qni, qns, qng, qnh, qnn, qvolg, qvolh
                sections["moist"]["species"] = "qv,qc,qr,qi,qs,qg,qh,qndrop,qnr,qni,qns,qng,qnh,qnn,qvolg,qvolh"
            elif mp_physics == 6:
                sections["moist"]["species"] = "qv, qc, qr, qi, qs, qg" if not has_physics_suite else "qv,qc,qr,qi,qs,qg"
            elif mp_physics == 2:  # Registry package linscheme: moist qv, qc, qr, qi, qs, qg
                sections["moist"]["species"] = "qv,qc,qr,qi,qs,qg"
            elif mp_physics == 4:  # Registry package wsm5scheme: moist qv, qc, qr, qi, qs
                sections["moist"]["species"] = "qv,qc,qr,qi,qs"
            elif mp_physics == 5:  # Registry package fer_mp_hires: moist qv, qc, qr, qi; scalar qt (CWM)
                sections["moist"]["species"] = "qv,qc,qr,qi,qt"
            elif mp_physics == 7:  # Registry package nuwrf4icescheme: moist qv, qc, qr, qi, qs, qg, qh
                sections["moist"]["species"] = "qv,qc,qr,qi,qs,qg,qh"
            elif mp_physics == 3:  # wsm3scheme: qv, qc (cloud water or ice), qr (rain or snow)
                sections["moist"]["species"] = "qv,qc,qr"
            elif mp_physics == 1:
                sections["moist"]["species"] = "qv, qc, qr"
            else:
                sections["moist"]["species"] = "qv"
        elif mp_physics > 0 or case_name in ("quarter_ss", "squall2d"):
            if mp_physics == 28:
                self.error("WRF mp_physics = 28 (aerosol-aware Thompson) is supported for real-data runs only.")
            if mp_physics == 10:
                self.error("WRF mp_physics = 10 (Morrison two-moment) is supported for real-data runs only.")
            if mp_physics in (50, 51):
                self.error(f"WRF mp_physics = {mp_physics} (P3) is supported for real-data runs only.")
            if mp_physics in (17, 18):
                self.error(f"WRF mp_physics = {mp_physics} (NSSL) is supported for real-data runs only.")
            if mp_physics in (3, 4):
                self.error(f"WRF mp_physics = {mp_physics} (WSM{5 if mp_physics == 4 else 3}) is supported for "
                           f"real-data runs only.")
            if mp_physics == 2:
                self.error("WRF mp_physics = 2 (Lin) is supported for real-data runs only.")
            if mp_physics == 5:
                self.error("WRF mp_physics = 5 (Ferrier-Aligo) is supported for real-data runs only.")
            if mp_physics == 7:
                self.error("WRF mp_physics = 7 (Goddard 4-ice) is supported for real-data runs only.")
            if mp_physics in (14, 16):
                self.error(f"WRF mp_physics = {mp_physics} (WDM{5 if mp_physics == 14 else 6}) is supported for "
                           f"real-data runs only.")
            sections["moist"] = {}
            if mp_physics == 8:
                sections["moist"]["species"] = "qv,qc,qr,qi,qs,qg,qni,qnr"
            elif mp_physics == 6:
                sections["moist"]["species"] = "qv, qc, qr, qi, qs, qg"
            else:
                sections["moist"]["species"] = "qv, qc, qr"

        # 11. Physics Section [phys]
        # diagnostic_output_calc (module_diag_misc.F): the buckets of RAINC / RAINNC (bucket_mm) and of the radiation
        # accumulations (bucket_J), the precipitation over prec_acc_dt minutes (every domain's entry)
        bucket_mm = self.get_opt("physics", "bucket_mm", -1.0)
        bucket_j = self.get_opt("physics", "bucket_j", -1.0)
        prec_acc = self.get_opt_list("physics", "prec_acc_dt")[:max(1, max_dom)]
        if (bucket_mm > 0 or bucket_j > 0 or any(v > 0 for v in prec_acc)) and not has_physics_suite:
            self.error("WRF bucket_mm / bucket_J / prec_acc_dt need the column physics (surface layer, land surface, "
                       "PBL or cumulus) in CPPWRF.")
        # WRF reads the auxinput4 records (SST, SEAICE, VEGFRA, ALBBCK, LAI into the history output) in every run with
        # sst_update = 1; CPPWRF reads wrflowinp with the column physics suite only
        if self.get_opt("physics", "sst_update", 0) != 0 and not has_physics_suite:
            self.error("WRF sst_update = 1 without surface-layer, land-surface, PBL, cumulus or radiation physics is "
                       "not supported by CPPWRF (wrflowinp is read with the column physics suite only).")
        if mp_physics != 0 or has_physics_suite:
            sections["phys"] = {}
            if mp_physics != 0:
                sections["phys"]["mp_physics"] = mp_physics
                if mp_physics == 40:
                    self.error("WRF mp_physics = 40 (Morrison with aerosols, module_mp_morr_two_moment_aero.F: predicted "
                               "droplet number, KZH and MSKF coupling) is not supported by CPPWRF.")
                elif mp_physics == 15:
                    self.error("WRF mp_physics = 15 (Ferrier-Aligo with advected rime factor QRIMEF, "
                               "FER_HIRES_ADVECT) is not supported by CPPWRF (mp_physics = 5 is).")
                elif mp_physics == 95:
                    self.error("WRF mp_physics = 95 (old Eta Ferrier, module_mp_etanew.F: qs instead of qi, "
                               "adv_moist_cond = .false.) is not supported by CPPWRF (mp_physics = 5 is).")
                elif mp_physics == 24:
                    self.error("WRF mp_physics = 24 (WSM7, module_mp_wsm7.F: WSM6 with hail) is not supported by "
                               "CPPWRF.")
                elif mp_physics == 106:
                    self.error("WRF mp_physics = 106 (WSM6R, module_mp_wsm6r.F) is not supported by CPPWRF.")
                elif mp_physics == 26:
                    self.error("WRF mp_physics = 26 (WDM7, module_mp_wdm7.F: WDM6 with hail) is not supported by "
                               "CPPWRF.")
                else:
                    self.check_supported("mp_physics", mp_physics)
            # progn = 1: prognostic droplet number QNDROP (prescribe_aerosol_mixactivate; Morrison then predicts the
            # droplet number, iinum = 0); WRF stops with it for the other schemes
            progn = self.get_opt_list("physics", "progn")[:max(1, max_dom)]
            if any(v not in (0, None) for v in progn):
                self.error(f"WRF progn = {progn} (prognostic cloud droplet number, module_mixactivate.F) is not "
                           f"supported by CPPWRF.")
            # thompson_init (qr_acr_qg, qr_acr_qs, freezeH2O): a missing or unreadable .dat table is fatal
            # instead of computed; write_thompson_tables only writes the computed tables (no effect on results)
            if self.get_opt("physics", "force_read_thompson", False) and mp_physics in (8, 28):
                sections["phys"]["force_read_thompson"] = True
            if mp_physics == 28:
                # check_a_mundo: use_aero_icbc / use_rap_aero_icbc give aer_init_opt 1 / 2 (the aerosol climatology
                # through metgrid, scalar_pblmix = 1); those and qna_update, dust_emis stay errors (not ported).
                # wif_input_opt 0 and 1 run wrf.exe alike (real.exe needs 1); 2 adds the black-carbon aerosols
                if wif == 1:  # 2 and other values: error above
                    sections["phys"]["wif_input_opt"] = wif
                if self._max_dom > 1 and wif == 1:
                    # wrfinput_d0N with QNWFA / QNIFA / QNWFA2D (the nest's input replaces the interpolated aerosols):
                    # not proven
                    self.error("WRF mp_physics = 28 with nests and wif_input_opt = 1 is not supported by CPPWRF "
                               "(proven with wif_input_opt = 0: the nest's aerosols from the parent).")
                # with nests: the nest's aerosols interpolated from the parent, fed back; proven in FP64 and FP32
                # (suite cases TAN3, TAN3R)
            self.get_opt("physics", "write_thompson_tables", True)
            # morr_two_moment_init: IHAIL = 1 (hail) if morr_rimed_ice = 1 (WRF's default), else 0 (graupel); the
            # option is read by Morrison (10, 40) only
            rimed = self.get_opt("physics", "morr_rimed_ice", 1)
            if mp_physics == 10:
                if rimed != 1:
                    sections["phys"]["morr_rimed_ice"] = 0
                    if rimed != 0:
                        self.notice(f"Option &physics.morr_rimed_ice = {rimed}: graupel (morr_two_moment_init sets "
                                    f"IHAIL = 1 only for morr_rimed_ice = 1).")
                # refl10cm_hm computes in DOUBLE PRECISION (REAL*16 in a plain -r8 build): not ported
                if self.get_opt("physics", "do_radar_ref", 0) == 1:
                    self.error("WRF do_radar_ref = 1 with mp_physics = 10 (Morrison's refl10cm_hm) is not supported "
                               "by CPPWRF.")
            elif rimed != 1:
                self.notice(f"Option &physics.morr_rimed_ice = {rimed}: no effect without Morrison (mp_physics 10).")
            if mp_physics in (50, 51):
                # P3 always computes REFL_10CM; do_radar_ref = 1 adds REFD_MAX (not ported)
                if self.get_opt("physics", "do_radar_ref", 0) == 1:
                    self.error(f"WRF do_radar_ref = 1 with mp_physics = {mp_physics} (P3) is not supported by CPPWRF.")
                if self._max_dom > 1:
                    # TH_OLD / QV_OLD (rusd) fed back and smoothed with the state; proven in FP64 (P3N3, P3NCN3)
                    self.warn(f"WRF mp_physics = {mp_physics} (P3) with nests: CPPWRF matches WRF in FP64 only (the "
                              "FP32 build refuses it: no real*4 reference).")
            if mp_physics == 5:
                # module_mp_fer_hires.F, proven on one domain against WRF -r8 (FER1, FERN). Not ported: nests (GID-
                # dependent RHgrd, module constants of the last initialised domain), the adaptive time step (DTPH of
                # phy_init), REFL_10CM (WRF computes none for FER_MP_HIRES: do_radar_ref, nwp_diagnostics), RRTMG with
                # icloud = 0 (its FER_MP_HIRES branch passes qc / qi outside the icloud test)
                if self._max_dom > 1:
                    self.error("WRF mp_physics = 5 (Ferrier-Aligo) with nests is not supported by CPPWRF (proven on "
                               "one domain only).")
                if self.get_opt("domains", "use_adaptive_time_step", False):
                    self.error("WRF mp_physics = 5 (Ferrier-Aligo) with use_adaptive_time_step is not supported by "
                               "CPPWRF.")
                if self.get_opt("physics", "do_radar_ref", 0) == 1 or self.get_opt("time_control", "nwp_diagnostics", 0) == 1:
                    self.error("WRF mp_physics = 5 (Ferrier-Aligo) with do_radar_ref = 1 / nwp_diagnostics = 1 is "
                               "not supported by CPPWRF (WRF computes no REFL_10CM for it).")
                rad4 = self.get_opt("physics", "ra_lw_physics", 0) == 4 or self.get_opt("physics", "ra_sw_physics", 0) == 4
                if rad4 and self.get_opt("physics", "icloud", 1) == 0:
                    self.error("WRF mp_physics = 5 (Ferrier-Aligo) with RRTMG and icloud = 0 is not supported by "
                               "CPPWRF (RRTMG's FER_MP_HIRES branch passes qc and qi outside its icloud test).")
                self.warn("WRF mp_physics = 5 (Ferrier-Aligo): CPPWRF matches WRF in FP64 only (the FP32 build "
                          "refuses it: no real*4 reference), on one domain.")
            if mp_physics == 7:
                # module_mp_gsfcgce_4ice_nuwrf.F, proven on one domain against WRF -r8 (GOD1: use_mp_re 1, GODR:
                # use_mp_re 0 and do_radar_ref 1) with RRTMG LW / SW. Not ported: nests, the adaptive time step,
                # nwp_diagnostics (diagnostic_output_nwp has no NUWRF4ICESCHEME case), other radiation schemes
                # (Goddard LW / SW: ra 5), the WRF-Chem coupling (gsfcgce_gocart_coupling)
                if self._max_dom > 1:
                    self.error("WRF mp_physics = 7 (Goddard 4-ice) with nests is not supported by CPPWRF (proven on "
                               "one domain only).")
                if self.get_opt("domains", "use_adaptive_time_step", False):
                    self.error("WRF mp_physics = 7 (Goddard 4-ice) with use_adaptive_time_step is not supported by "
                               "CPPWRF.")
                if self.get_opt("time_control", "nwp_diagnostics", 0) == 1:
                    self.error("WRF mp_physics = 7 (Goddard 4-ice) with nwp_diagnostics = 1 is not supported by CPPWRF.")
                if self.get_opt("physics", "ra_lw_physics", 0) != 4 or self.get_opt("physics", "ra_sw_physics", 0) != 4:
                    self.error("WRF mp_physics = 7 (Goddard 4-ice) is supported by CPPWRF with RRTMG LW and SW only "
                               "(ra_lw_physics = ra_sw_physics = 4).")
                self.warn("WRF mp_physics = 7 (Goddard 4-ice): CPPWRF matches WRF in FP64 only (the FP32 build "
                          "refuses it: no real*4 reference), on one domain.")
            if mp_physics in (17, 18):
                self.nssl_options(mp_physics)
                sections["phys"]["mp_physics"] = 18  # check_a_mundo: mp_physics 17 becomes 18
            # WSM5's refl10cm_wsm5 computes in DOUBLE PRECISION (REAL*16 in a plain -r8 build): not ported; WSM3 has no
            # reflectivity (WRF leaves REFL_10CM 0)
            # WDM5 / WDM6: refl10cm_wdm5 / _wdm6 compute in DOUBLE PRECISION (REAL*16 in a plain -r8 build): not
            # ported; the CCN number NN starts from ccn_conc (start_em, wdm5 / wdm6 at itimestep 1) and flows in at the
            # boundaries (flow_dep_bdy_qnn); WDM6's land mask XLAND comes with the column physics
            ccn = self.get_opt("physics", "ccn_conc", 1.0e8)
            if mp_physics in (14, 16):
                wdm = f"mp_physics = {mp_physics} (WDM{5 if mp_physics == 14 else 6}"
                if self.get_opt("physics", "do_radar_ref", 0) == 1:
                    self.error(f"WRF do_radar_ref = 1 with {wdm}'s refl10cm_wdm{5 if mp_physics == 14 else 6}) is "
                               f"not supported by CPPWRF.")
                if mp_physics == 16 and not has_physics_suite:
                    self.error("WRF mp_physics = 16 (WDM6) needs the column physics (surface layer, land surface, "
                               "PBL or cumulus) in CPPWRF.")
                if ccn != 1.0e8:
                    sections["phys"]["ccn_conc"] = ccn
            elif ccn != 1.0e8:
                self.notice(f"Option &physics.ccn_conc = {ccn}: no effect without WDM (mp_physics 14 / 16).")
            # Lin (module_mp_lin.F): refl10cm_lin computes in DOUBLE PRECISION (REAL*16 in a plain -r8 build): not
            # ported (do_radar_ref = 1, also set by nwp_diagnostics = 1); proven in suite cases L4 and LINN3
            if mp_physics == 2:
                if (self.get_opt("physics", "do_radar_ref", 0) == 1 or
                        self.get_opt("time_control", "nwp_diagnostics", 0) == 1):
                    self.error("WRF do_radar_ref = 1 (or nwp_diagnostics = 1, which sets it) with mp_physics = 2 "
                               "(Lin's refl10cm_lin) is not supported by CPPWRF.")
                # with nests: the nest functions of the Lin species (qv ... qg, RAINNC, SNOWNC, GRAUPELNC) are WSM6's;
                # proven in FP64 and FP32 (suite cases LINN3, LINN3R)
            if mp_physics in (3, 4) and self.get_opt("physics", "do_radar_ref", 0) == 1:
                self.error(f"WRF do_radar_ref = 1 with mp_physics = {mp_physics} (WSM{5 if mp_physics == 4 else 3}) "
                           f"is not supported by CPPWRF.")

            if has_physics_suite:
                sections["phys"]["sf_sfclay_physics"] = sf_sfclay
                sections["phys"]["sf_surface_physics"] = sf_surface
                sections["phys"]["bl_pbl_physics"] = bl_pbl
                sections["phys"]["cu_physics"] = cu_physics
                sections["phys"]["ra_lw_physics"] = ra_lw
                sections["phys"]["ra_sw_physics"] = ra_sw
                # CPPWRF's column physics (src/phys/driver/suite.cpp) runs a surface layer over a land surface model:
                # wrf.exe runs one without the other, the model stops at its start ("PhysicsSuite: only
                # sf_sfclay_physics=1|2|4|5|7, sf_surface_physics=1|2|3|4")
                if sf_surface == 0 and (sf_sfclay != 0 or bl_pbl != 0):
                    active = ", ".join(f"{k} = {v}" for k, v in (("sf_sfclay_physics", sf_sfclay),
                                                                ("bl_pbl_physics", bl_pbl)) if v)
                    self.error(f"WRF sf_surface_physics = 0 (no land surface model) with {active} is not supported "
                               "by CPPWRF: its surface layer and PBL run with a land surface model "
                               "(sf_surface_physics = 1 slab, 2 Noah, 3 RUC or 4 Noah-MP).")
                elif sf_sfclay == 0 and sf_surface != 0:
                    self.error(f"WRF sf_sfclay_physics = 0 (no surface layer) with sf_surface_physics = {sf_surface} "
                               "is not supported by CPPWRF: its land surface models run with a surface layer scheme "
                               "(sf_sfclay_physics = 1, 2, 4, 5 or 7).")
                elif sf_sfclay == 0 and sf_surface == 0:
                    # cumulus or radiation without a surface layer and a land surface model: wrf.exe runs them
                    # (module_physics_init.F:3316-3409 sfclay_select and :3414-3851 sfc_select do nothing for 0), but
                    # CPPWRF's column physics suite needs both, and the model stops at its start
                    # (src/phys/driver/suite.cpp PhysicsSuite with cu_physics; src/cases/model.cpp with radiation only)
                    if cu_physics != 0:
                        self.error(f"WRF cu_physics = {cu_physics} without sf_sfclay_physics and sf_surface_physics is "
                                   "not supported by CPPWRF (cppwrf would stop: \"PhysicsSuite: only "
                                   "sf_sfclay_physics=1|2|4|5|7, sf_surface_physics=1|2|3|4|7, "
                                   "bl_pbl_physics=0|1|2|4|5|7|8\"): its cumulus schemes run in the column physics suite with a surface "
                                   "layer and a land surface model.")
                    else:
                        self.error(f"WRF ra_lw_physics = {ra_lw} / ra_sw_physics = {ra_sw} without surface-layer, "
                                   "land-surface, PBL or cumulus physics is not supported by CPPWRF (cppwrf would "
                                   "stop: \"phys.ra_lw/ra_sw_physics without surface-layer, land-surface, PBL or "
                                   "cumulus physics is not supported\"): its radiation runs in the column physics "
                                   "suite with a surface layer and a land surface model.")

                # radiation_driver: a LW scheme needs a SW scheme and the reverse (wrf_error_fatal); CPPWRF ports
                # RRTMG or RRTM LW with RRTMG or Dudhia SW
                if (ra_lw == 0) != (ra_sw == 0):
                    self.error(f"WRF ra_lw_physics = {ra_lw} with ra_sw_physics = {ra_sw}: wrf.exe stops (a longwave "
                               f"scheme needs a shortwave scheme and the reverse).")
                elif ra_lw == 3 or ra_sw == 3:
                    # module_ra_cam.F (camrad: radclwmx / radcswmx, CAM_ABS_DATA, CAM_AEROPT_DATA) is not ported
                    self.error(f"WRF CAM radiation (ra_lw_physics = 3 / ra_sw_physics = 3) is not ported to CPPWRF "
                               f"(got ra_lw_physics = {ra_lw}, ra_sw_physics = {ra_sw}); use ra_lw_physics = 4 or 1 "
                               f"with ra_sw_physics = 4 or 1.")
                elif ra_lw != 0 and (ra_lw not in (1, 4) or ra_sw not in (1, 4)):
                    self.error(f"CPPWRF supports ra_lw_physics = 4 (RRTMG) or 1 (RRTM) with ra_sw_physics = 4 (RRTMG) "
                               f"or 1 (Dudhia) (got ra_lw_physics = {ra_lw}, ra_sw_physics = {ra_sw}).")
                # swinit (Dudhia): CSSCA = swrad_scat * 1.e-5; the other schemes do not read it
                swrad_scat = self.get_opt("physics", "swrad_scat", 1.0)
                if ra_sw == 1 and float(swrad_scat) != 1.0:
                    sections["phys"]["swrad_scat"] = swrad_scat

                if ra_lw != 0 or ra_sw != 0 or radt != 0:
                    # as given: stepra = nint(radt*60/dt) and calc_coszen at xtime + radt/2 use it
                    sections["phys"]["radt"] = radt
                if bldt > 0:
                    sections["phys"]["bldt"] = bldt
                if cudt > 0:
                    sections["phys"]["cudt"] = cudt
                if bucket_mm > 0:
                    sections["phys"]["bucket_mm"] = bucket_mm
                if bucket_j > 0:
                    sections["phys"]["bucket_j"] = bucket_j
                    # ra_init: bucket_J needs the AC* arrays of CAM or RRTMG LW and SW on every domain
                    for d in range(max(1, max_dom)):
                        if (self.get_dom_opt("physics", "ra_lw_physics", d, 0) != 4
                                or self.get_dom_opt("physics", "ra_sw_physics", d, 0) != 4):
                            self.error("WRF bucket_J > 0 needs CAM or RRTMG radiation on every domain (wrf.exe stops: "
                                       "'Need CAM or RRTMG radiation for bucket_J option').")
                            break
                if prec_acc and prec_acc[0] > 0:
                    sections["phys"]["prec_acc_dt"] = prec_acc[0]
                if any(v > 0 for v in prec_acc):  # check_a_mundo: prec_acc_opt = 1, the fields on every domain
                    sections["phys"]["prec_acc_opt"] = 1

                # num_soil_layers: share/module_check_a_mundo.F set_physics_rconfigs sets it from sf_surface_physics
                # of domain 1 before wrf.exe allocates the domains (5 slab, 4 Noah and Noah-MP, 6 or 9 RUC: other RUC
                # values become 6), whatever the namelist says; the history then has that soil dimension and the
                # same values (WRF 4.8.0 real*8, P1 with num_soil_layers = 5: wrfout identical to 4). The translator
                # writes WRF's value and notes a namelist value it replaces
                ruc_nl = self.get_opt("physics", "num_soil_layers", 6)
                wrf_nl = {1: 5, 2: 4, 4: 4, 7: 2, 3: ruc_nl if ruc_nl in (6, 9) else 6}.get(sf_surface)
                if wrf_nl is not None:
                    num_soil = self.get_opt("physics", "num_soil_layers", wrf_nl)
                    if num_soil != wrf_nl:
                        self.notice(f"Option &physics.num_soil_layers = {num_soil} is replaced by {wrf_nl} with "
                                    f"sf_surface_physics = {sf_surface}, as wrf.exe does (check_a_mundo).")
                    sections["phys"]["num_soil_layers"] = wrf_nl
                if sf_surface == 1:
                    # module_sf_slab.F: ifsnow 1 limits TSK and the top soil layer under snow to 273.16 K, 0 neither
                    # (other values: TSK only, not verified)
                    ifsnow = self.get_opt("physics", "ifsnow", 1)
                    if ifsnow not in (0, 1):
                        self.error(f"WRF ifsnow = {ifsnow} is not supported with sf_surface_physics = 1; "
                                   "CPPWRF supports 0 and 1.")
                    elif ifsnow != 1:
                        sections["phys"]["ifsnow"] = ifsnow
                elif sf_surface == 3:
                    if sf_sfclay not in (1, 2):
                        self.error("WRF sf_surface_physics = 3 (RUC) is supported with sf_sfclay_physics = 1 or 2 only "
                                   "(the MYNN surface layer's RUC branches are not ported).")
                    if mp_physics == 0:
                        self.error("WRF sf_surface_physics = 3 (RUC) needs a microphysics with cloud water (qc_curr).")

                tbl_dir = self.table_dir
                if not tbl_dir:
                    wrf_runs = os.environ.get("CPPWRF_WRF_RUNS")
                    # the WRF run directory first: wrf.exe reads its tables there (including the Thompson
                    # .dat tables, which CPPWRF otherwise computes)
                    candidates = []
                    if self.namelist_path:
                        candidates.append(os.path.dirname(os.path.abspath(self.namelist_path)))
                        candidates.append(os.path.join(os.path.dirname(self.namelist_path), "wrf_run"))
                    if wrf_runs:
                        candidates.append(os.path.join(wrf_runs, "wrf_run"))
                    req_tbls = ["LANDUSE.TBL"]
                    if sf_surface == 4:
                        req_tbls.append("NoahmpTable.TBL")
                    for cand in candidates:
                        if cand and all(os.path.exists(os.path.join(cand, t)) for t in req_tbls):
                            tbl_dir = cand
                            break
                    if not tbl_dir:
                        tbl_dir = os.path.join(wrf_runs, "wrf_run") if wrf_runs else "${CPPWRF_WRF_RUNS}/wrf_run"
                sections["phys"]["table_dir"] = tbl_dir

                # WRF 4.8 turbulent orographic form drag of sfclayrev (needs VAR in wrfinput)
                sstu = self.get_opt("physics", "sst_update", 0)
                if sstu not in (0, 1):
                    self.error(f"WRF sst_update = {sstu} is not supported; CPPWRF supports 0 and 1.")
                elif sstu == 1:
                    if sf_surface in (1, 3):
                        self.error(f"WRF sst_update = 1 with sf_surface_physics = {sf_surface} is not supported "
                                   "(no reference run).")
                    io4 = self.get_opt("time_control", "io_form_auxinput4", 0)
                    if io4 == 0:
                        self.error("WRF sst_update = 1 needs io_form_auxinput4 /= 0 (as WRF).")
                    elif io4 != 2:
                        self.error(f"WRF io_form_auxinput4 = {io4} is not supported; CPPWRF reads NetCDF "
                                   "wrflowinp files (io_form_auxinput4 = 2).")
                    for k in ("auxinput4_interval_s", "auxinput4_interval_h", "auxinput4_interval_d", "auxinput4_interval_y",
                              "auxinput4_begin_s", "auxinput4_begin_m", "auxinput4_begin_h", "auxinput4_begin_d",
                              "auxinput4_begin_y", "auxinput4_interval_m"):
                        if any(v not in (0, None) for v in self.get_opt_list("time_control", k)[:max(1, max_dom)]):
                            self.error(f"WRF {k} is not supported; CPPWRF reads auxinput4_interval (minutes).")
                    iv = self.get_opt("time_control", "auxinput4_interval", 0)
                    if not iv:
                        self.error("WRF sst_update = 1 needs auxinput4_interval (minutes).")
                    if any(v is not None and v < 0 for v in
                           self.get_opt_list("time_control", "auxinput4_interval")[:max(1, max_dom)]):
                        self.error("WRF auxinput4_interval < 0 is not supported.")
                    sections["phys"]["sst_update"] = 1
                    sections["phys"]["auxinput4_interval"] = iv
                    # Registry default auxinput4_d<domain>_<date> (one file per time): the model reads one file
                    inname = str(self.get_opt("time_control", "auxinput4_inname",
                                              "auxinput4_d<domain>_<date>")).strip("'\"")
                    if any(t != "<domain>" for t in re.findall(r"<[^>]*>", inname)):
                        self.error(f"WRF auxinput4_inname = '{inname}': only <domain> is supported in the file name "
                                   "(set auxinput4_inname = 'wrflowinp_d<domain>' as real.exe's output).")
                    if inname != "wrflowinp_d<domain>":
                        sections["real"]["wrflowinp"] = inname.replace("<domain>", "01")
                    # each nest reads its wrflowinp_d0N every auxinput4_interval(id) (set_timekeeping_alarms: a
                    # missing entry is 0 and its alarm never rings)
                    for d in range(1, max_dom):
                        tag = f"d{d + 1:02d}"
                        iv_d = self.get_dom_opt("time_control", "auxinput4_interval", d, 0, fallback_d0=False)
                        if iv_d != iv:
                            sections.setdefault(tag, {})["phys_auxinput4_interval"] = iv_d
                        if inname != "wrflowinp_d<domain>":
                            sections.setdefault(tag, {})["wrflowinp"] = inname.replace("<domain>", f"{d + 1:02d}")
                # skin SST (module_sf_sstskin.F) and the deep soil temperature update (module_sf_tmnupdate.F): one
                # value for every domain (Registry entries 1), ported with the Noah LSM; check_a_mundo stops
                # tmn_update = 1 with lagday = 1
                for sk_key in ("sst_skin", "tmn_update"):
                    sk_val = self.get_opt("physics", sk_key, 0)
                    if sk_val not in (0, 1):
                        self.error(f"WRF {sk_key} = {sk_val} is not supported; CPPWRF supports 0 and 1.")
                    elif sk_val == 1:
                        if sf_surface != 2:
                            self.error(f"WRF {sk_key} = 1 is supported with sf_surface_physics = 2 (Noah) only "
                                       "(no reference run with the other land surface models).")
                        if self.get_opt("domains", "use_adaptive_time_step", False):
                            self.error(f"WRF {sk_key} = 1 with use_adaptive_time_step is not supported by CPPWRF.")
                        sections["phys"][sk_key] = 1
                if self.get_opt("physics", "tmn_update", 0) == 1:
                    lagday = self.get_opt("physics", "lagday", 150)
                    if lagday == 1:
                        self.error("--- ERROR: Using tmn_update=1 requires lagday=150 (WRF's check_a_mundo).")
                    elif not isinstance(lagday, int) or lagday < 1:
                        self.error(f"WRF lagday = {lagday} is not a number of days.")
                    elif lagday != 150:
                        sections["phys"]["lagday"] = lagday
                elif self.has_opt("physics", "lagday"):
                    lagday = self.get_opt("physics", "lagday", 150)
                    if lagday != 150:
                        self.notice(f"Option &physics.lagday = {lagday}: no effect with tmn_update = 0.")
                # sea-ice parameters: CPPWRF runs with WRF's defaults only (no reference run with others)
                for si_key, si_def in (("seaice_albedo_default", 0.65), ("seaice_thickness_default", 3.0),
                                       ("seaice_snowdepth_max", 1.e10), ("seaice_snowdepth_min", 0.001)):
                    si_val = self.get_opt("physics", si_key, si_def)
                    if abs(float(si_val) - si_def) > 1e-12 * si_def:
                        self.error(f"WRF {si_key} = {si_val} is not supported; CPPWRF uses WRF's default {si_def}.")
                fsi = self.get_opt("physics", "fractional_seaice", 0)
                if fsi not in (0, 1):
                    self.error(f"WRF fractional_seaice = {fsi} is not supported; CPPWRF supports 0 and 1.")
                elif fsi == 1:
                    if sf_surface not in (2, 4) or sf_sfclay not in (1, 2):
                        self.error("WRF fractional_seaice = 1 needs sf_surface_physics 2 or 4 and sf_sfclay_physics 1 or 2.")
                    sections["phys"]["fractional_seaice"] = 1
                    if self.get_opt("physics", "tice2tsk_if2cold", False):
                        sections["phys"]["tice2tsk_if2cold"] = True
                elif self.get_opt("physics", "tice2tsk_if2cold", False):
                    self.notice("--- WARNING: You set tice2tsk_if2cold = .true.,  but fractional_seaice = 0; "
                                "tice2tsk_if2cold will have no effect on results.")
                if self.get_opt("physics", "kim_tofd", False):
                    sections["phys"]["kim_tofd"] = True
                    tofd_factor = self.get_opt("physics", "tofd_factor", 0.003)
                    if tofd_factor != 0.003:
                        sections["phys"]["tofd_factor"] = tofd_factor
                elif self.has_opt("physics", "tofd_factor"):
                    tofd_factor = self.get_opt("physics", "tofd_factor", 0.003)
                    if tofd_factor != 0.003:
                        sections["phys"]["tofd_factor"] = tofd_factor
                # sf_sfclayrev.F90: isftcflx (z0t / z0q and roughness over water) and iz0tlnd (z0t over land); WRF
                # passes them to the surface layers only (MYJSFC ignores them, Noah-MP's IZ0TLND is "not used", the
                # MYNN surface layer of WRF 4.8 reads sf_mynn_sfcflux_* instead); iz0tlnd > 2 leaves czil undefined
                for key in ("isftcflx", "iz0tlnd"):
                    val = self.get_opt("physics", key, 0)
                    if val not in (0, 1, 2):
                        self.error(f"WRF {key} = {val} is not supported; CPPWRF supports 0, 1 and 2.")
                    elif val != 0:
                        sections["phys"][key] = val
                # module_sf_mynnsfc_land / _water.F90: the z0 / zt forms of the MYNN surface layer (max_domains options
                # passed by mynnsfc_driver only); the GFS forms (land 4, water 5) are not ported
                if 5 in self.get_opt_list("physics", "sf_sfclay_physics")[:max(1, self._max_dom)] or sf_sfclay == 5:
                    for mk, mdef, mok in (("sf_mynn_sfcflux_land", 0, (0, 1, 2, 3)),
                                          ("sf_mynn_sfcflux_water", 1, (0, 1, 2, 3, 4))):
                        vals = self.get_opt_list("physics", mk)[:max(1, self._max_dom)] or [mdef]
                        if any(v not in mok for v in vals):
                            bad = next(v for v in vals if v not in mok)
                            self.error(f"WRF {mk} = {bad} is not supported; CPPWRF's MYNN surface layer supports "
                                       f"{mk} = {', '.join(str(v) for v in mok)}.")
                        elif any(v != vals[0] for v in vals):
                            self.error(f"WRF {mk} with different values per domain ({vals}) is not supported by "
                                       "CPPWRF.")
                        elif vals[0] != mdef:
                            sections["phys"][mk] = vals[0]

                if bl_pbl == 5 or sf_sfclay == 5:
                    # MYNN options (Registry.EM_COMMON). Most are max_domains options that WRF passes per domain
                    # (config_flags in module_pbl_driver / module_surface_driver), so every domain's value is checked
                    # (a missing entry is the Registry default, pad_max_domains), each in its own namelist group
                    # (pert_mynn, spp_pbl: &stoch). Ported values (module_bl_mynnedmf.F90's branches) must be the
                    # same on all domains; the others stay at WRF's default.
                    mynn_ported = {  # option: (WRF default, values with a port)
                        "bl_mynn_tkeadvect": (False, (False, True)), "bl_mynn_cloudpdf": (2, (0, 1, -1, 2, -2)),
                        "bl_mynn_mixlength": (1, (0, 1, 2)), "bl_mynn_edmf": (1, (0, 1)),
                        "bl_mynn_edmf_mom": (1, (0, 1)), "bl_mynn_edmf_tke": (0, (0, 1)),
                        "bl_mynn_mixscalars": (0, (0, 1)), "bl_mynn_output": (0, (0, 1)),
                        "bl_mynn_cloudmix": (1, (0, 1)), "bl_mynn_mixqt": (0, (0, 1)), "bl_mynn_ess": (1, (0, 1)),
                        "tke_budget": (0, (0, 1))}
                    mynn_defaults = (("bl_mynn_edmf_dd", 0), ("bl_mynn_mixaerosols", 1), ("bl_mynn_mixnumcon", 0),
                                     ("pert_mynn", False), ("spp_pbl", 0), ("mynn_chem_vertmx", False))
                    if bl_pbl != 5:  # the PBL options matter only with the MYNN PBL; check_a_mundo resets edmf/edmf_dd/output
                        mynn_reset = {"bl_mynn_edmf", "bl_mynn_edmf_dd", "bl_mynn_output"}
                        mynn_defaults = (tuple((k, d) for k, (d, _) in mynn_ported.items() if k not in mynn_reset)
                                         + tuple((k, d) for k, d in mynn_defaults if k not in mynn_reset))
                        mynn_ported = {}
                    for mk, (mdef, mok) in mynn_ported.items():
                        vals = self.get_opt_list("physics", mk)[:max(1, self._max_dom)] or [mdef]
                        if any(v not in mok for v in vals):
                            bad = next(v for v in vals if v not in mok)
                            self.error(f"WRF {mk} = {bad} is not supported; CPPWRF's MYNN supports {mk} = "
                                       f"{', '.join(str(v) for v in mok)}.")
                        elif any(v != vals[0] for v in vals):
                            self.error(f"WRF {mk} with different values per domain ({vals}) is not supported by "
                                       "CPPWRF.")
                        elif vals[0] != mdef:
                            sections["phys"][mk] = vals[0]
                    for mk, mdef in mynn_defaults:  # every domain's entry (most are max_domains options)
                        grp = REGISTRY_DEFAULTS.get(mk, ("physics",))[0]
                        for v in self.get_opt_list(grp, mk)[:max(1, self._max_dom)]:
                            if v != mdef:
                                self.error(f"WRF {mk} = {v} is not supported; CPPWRF's MYNN uses WRF's default "
                                           f"{mk} = {mdef}.")
                                break
                    closure = self.get_opt("physics", "bl_mynn_closure", 2.6)
                    if bl_pbl == 5 and not any(abs(float(closure) - c) < 1e-9 for c in (2.5, 2.6, 3.0)):
                        self.error(f"WRF bl_mynn_closure = {closure} is not supported; CPPWRF's MYNN supports 2.5, 2.6 "
                                   "and 3.0.")
                    elif bl_pbl == 5 and abs(float(closure) - 2.6) > 1e-9:
                        sections["phys"]["bl_mynn_closure"] = float(closure)
                    # module_physics_init.F pbl_init: MYNNPBLSCHEME stops unless isfc is 5, 1 or 2
                    if bl_pbl == 5 and sf_sfclay not in (1, 2, 5):
                        self.error("WRF bl_pbl_physics = 5 (MYNN) needs sf_sfclay_physics = 1, 2 or 5 (module_physics_init: "
                                   "use mynnsfc or sfclay or myjsfc scheme for this pbl option).")
                    # the sfclayrev / MYJSFC sea-ice wrappers are verified with YSU / MYJ only
                    if bl_pbl == 5 and fsi == 1:
                        self.error("WRF bl_pbl_physics = 5 (MYNN) with fractional_seaice = 1 is not supported by CPPWRF.")
                    if bl_pbl == 5 and mp_physics == 28:
                        self.error("WRF bl_pbl_physics = 5 with mp_physics = 28 (MYNN mixing of the aerosols, "
                                   "bl_mynn_mixaerosols) is not supported by CPPWRF.")
                    elif bl_pbl == 5 and mp_physics == 2:
                        self.error("WRF bl_pbl_physics = 5 (MYNN) with mp_physics = 2 (Lin) is not supported by CPPWRF "
                                   "(not proven against WRF).")
                    elif bl_pbl == 5 and mp_physics not in (4, 6, 8, 10, 14, 16, 17, 18):
                        self.error("WRF bl_pbl_physics = 5 needs a microphysics with qc, qi and qs (mp_physics 4, 6, "
                                   "8, 10, 14, 16, 17 or 18): WRF passes the MYNN-EDMF an uninitialised snow content "
                                   "otherwise.")
                    if bl_pbl == 5 and (self.get_opt("physics", "ishallow", 0) > 0
                                        or any(v > 0 for v in self.get_opt_list("physics", "shcu_physics")[:max(1, self._max_dom)])):
                        if sections["phys"].get("bl_mynn_edmf", 1) > 0:
                            self.error("WRF bl_mynn_edmf > 0 requires shcu_physics = 0 and ishallow = 0 "
                                       "(\"--- ERROR: bl_mynn_edmf > 0 requires both shcu_physics=0 & ishallow=0\", "
                                       "check_a_mundo).")
                # module_physics_init.F pbl_select: YSU needs isfc = 1 (sfclay), MYJ isfc = 2 (myjsfc)
                if bl_pbl == 1 and sf_sfclay != 1:
                    self.error("WRF bl_pbl_physics = 1 (YSU) needs sf_sfclay_physics = 1 "
                               "(module_physics_init: use sfclay scheme for this pbl option).")
                if bl_pbl == 2 and sf_sfclay != 2:
                    self.error("WRF bl_pbl_physics = 2 (MYJ) needs sf_sfclay_physics = 2 "
                               "(module_physics_init: use myjsfc scheme for this pbl option).")
                # module_physics_init.F pbl_select: ACM2 needs isfc = 1 (sfclay) or 7 (pxsfc); module_pbl_driver passes
                # qc_curr (fatal 'Lack arguments to call ACM2 pbl' without it) and qi_curr (read without ice)
                if bl_pbl == 7 and sf_sfclay not in (1, 7):
                    self.error("WRF bl_pbl_physics = 7 (ACM2) needs sf_sfclay_physics = 1 or 7 "
                               "(module_physics_init: use sfclay or pxsfc scheme for this pbl option).")
                if bl_pbl == 7 and mp_physics == 2:
                    self.error("WRF bl_pbl_physics = 7 (ACM2) with mp_physics = 2 (Lin) is not supported by CPPWRF "
                               "(not proven against WRF).")
                elif bl_pbl == 7 and mp_physics not in (4, 6, 8, 10, 14, 16, 17, 18, 28, 50, 51):
                    self.error("WRF bl_pbl_physics = 7 (ACM2) needs a microphysics with qc and qi (mp_physics 4, 6, 8, "
                               "10, 14, 16, 17, 18, 28, 50 or 51): WRF stops without qc and reads an absent qi "
                               "otherwise.")
                # module_physics_init.F pbl_select: BouLac needs isfc = 1 (sfclay) or 2 (myjsfc)
                if bl_pbl == 8 and sf_sfclay not in (1, 2):
                    self.error("WRF bl_pbl_physics = 8 (BouLac) needs sf_sfclay_physics = 1 or 2 "
                               "(module_physics_init: use sfclay or myjsfc scheme for this pbl option).")
                # module_physics_init.F pbl_select: QNSE needs isfc = 4 (qnsesfc); QNSESFC is ported with the QNSE PBL
                # only, with or without the EDKF mass flux (mfshconv = 1, WRF's default: module_bl_mfshconvpbl.F;
                # check_a_mundo resets mfshconv to 0 for the other PBL schemes), without QNSESFC_SEAICE_WRAPPER
                if bl_pbl == 4 and sf_sfclay != 4:
                    self.error("WRF bl_pbl_physics = 4 (QNSE) needs sf_sfclay_physics = 4 "
                               "(module_physics_init: use qnsesfc scheme for this pbl option).")
                if sf_sfclay == 4 and bl_pbl != 4:
                    self.error("WRF sf_sfclay_physics = 4 (QNSE surface layer) is supported with bl_pbl_physics = 4 "
                               "(QNSE) only by CPPWRF.")
                mfshconv = self.get_opt_list("physics", "mfshconv")[:max(1, self._max_dom)] or [1]
                if bl_pbl == 4:
                    # the EDKF mass flux (WRF's default 1) or none; always written, so that the tier table sees it
                    if any(v not in (0, 1) for v in mfshconv):
                        self.error(f"WRF mfshconv = {mfshconv}: CPPWRF supports 0 and 1 (the EDKF mass-flux shallow "
                                   "convection of module_bl_mfshconvpbl.F).")
                    elif len(set(mfshconv)) > 1:
                        self.error(f"WRF mfshconv = {mfshconv}: CPPWRF needs the same value on every domain.")
                    else:
                        sections["phys"]["mfshconv"] = mfshconv[0]
                if sf_sfclay == 4 and fsi == 1:
                    self.error("WRF sf_sfclay_physics = 4 with fractional_seaice = 1 (QNSESFC_SEAICE_WRAPPER) is not "
                               "supported by CPPWRF.")
                if bl_pbl == 11:
                    self.error("WRF bl_pbl_physics = 11 (Shin-Hong scale-aware PBL, physics_mmm/bl_shinhong.F90) is "
                               "not supported by CPPWRF.")
                # the Pleim-Xiu surface layer is ported with ACM2 and Noah (the combination with a WRF reference); its
                # sea-ice wrapper (PXSFCLAY_SEAICE_WRAPPER) is not ported
                if sf_sfclay == 7 and (bl_pbl != 7 or sf_surface not in (2, 7)):
                    self.error("WRF sf_sfclay_physics = 7 (Pleim-Xiu) is supported with bl_pbl_physics = 7 (ACM2) and "
                               "sf_surface_physics = 2 (Noah) or 7 (Pleim-Xiu LSM) only.")
                if sf_sfclay == 7 and fsi == 1:
                    self.error("WRF sf_sfclay_physics = 7 with fractional_seaice = 1 (PXSFCLAY_SEAICE_WRAPPER) is not "
                               "supported by CPPWRF.")
                if sf_sfclay == 7 and self.get_opt("physics", "isfflx", 1) == 0:
                    self.error("WRF sf_sfclay_physics = 7 with isfflx = 0 is not supported by CPPWRF.")
                if sf_surface == 7:
                    # module_sf_pxlsm.F, ported with PXSFCLAY + ACM2 (the WRF reference runs PX1 / PX1M) without the
                    # soil nudging (pxlsm_soil_nudge = 1 reads wrfsfdda analyses: not ported), FP64 only
                    if sf_sfclay != 7 or bl_pbl != 7:
                        self.error("WRF sf_surface_physics = 7 (Pleim-Xiu LSM) is supported with sf_sfclay_physics = 7 "
                                   "(Pleim-Xiu surface layer) and bl_pbl_physics = 7 (ACM2) only.")
                    nudge = self.get_opt_list("fdda", "pxlsm_soil_nudge")
                    if any(v != 0 for v in nudge[:max(1, self._max_dom)]):
                        self.error(f"WRF pxlsm_soil_nudge = {nudge}: the Pleim-Xiu soil nudging (wrfsfdda analyses) "
                                   "is not supported by CPPWRF.")
                    for pk, dflt, ok in (("pxlsm_smois_init", 1, (0, 1)), ("pxlsm_modis_veg", 0, (0, 1))):
                        v = self.get_opt("physics", pk, dflt)
                        if v not in ok:
                            self.error(f"WRF {pk} = {v} is not supported by CPPWRF (0 or 1).")
                        elif v != dflt:
                            sections["phys"][pk] = v
                    if fsi == 1:
                        self.error("WRF sf_surface_physics = 7 with fractional_seaice = 1 is not supported by CPPWRF.")
                    if self.get_opt("physics", "num_soil_cat", 16) != 16:
                        self.error("WRF sf_surface_physics = 7 needs num_soil_cat = 16 (SOILPROP reads 16 soil "
                                   "categories).")
                    self.warn("WRF sf_surface_physics = 7 (Pleim-Xiu LSM): CPPWRF matches WRF in FP64 only (the FP32 "
                              "build refuses it: no real*4 reference), on one domain.")
                if bl_pbl == 1 and sf_sfclay != 1:
                    self.error("WRF bl_pbl_physics = 1 (YSU) needs sf_sfclay_physics = 1 (module_physics_init: "
                               "'Use sf_sfclay_physics= 1 or 91 for this pbl option').")
                self.check_supported("sf_sfclay_physics", sf_sfclay)
                self.check_supported("sf_surface_physics", sf_surface)
                self.check_supported("bl_pbl_physics", bl_pbl)
                self.check_supported("cu_physics", cu_physics)
                self.check_supported("ra_lw_physics", ra_lw)
                self.check_supported("ra_sw_physics", ra_sw)

                if sf_surface == 4:
                    noahmp_keys = (
                        "dveg", "opt_crs", "opt_btr", "opt_runsrf", "opt_runsub",
                        "opt_sfc", "opt_frz", "opt_inf", "opt_rad", "opt_alb",
                        "opt_snf", "opt_tbot", "opt_stc", "opt_gla", "opt_rsf",
                        "opt_soil", "opt_pedo", "opt_crop", "opt_irr", "opt_irrm",
                        "opt_infdv", "opt_tdrn", "opt_tksno", "opt_compact",
                        "opt_scf", "opt_wetland", "soiltstep",
                    )
                    for nk in noahmp_keys:
                        if self.has_opt("noah_mp", nk):
                            sections["phys"][nk] = self.get_opt("noah_mp", nk)
                        elif self.has_opt("physics", nk):
                            sections["phys"][nk] = self.get_opt("physics", nk)
                    for grp_nm in ("noah_mp", "physics"):
                        if self.has_opt(grp_nm, "opt_run"):
                            opt_run_val = self.get_opt(grp_nm, "opt_run")
                            sections["phys"].setdefault("opt_runsrf", opt_run_val)
                            sections["phys"].setdefault("opt_runsub", opt_run_val)
                    for nk, allowed in SUPPORTED_NOAHMP_OPTIONS.items():
                        if nk in sections["phys"] and sections["phys"][nk] not in allowed:
                            self.error(f"WRF Noah-MP {nk} = {sections['phys'][nk]} is not supported; "
                                       f"CPPWRF supports {list(allowed)}.")
                    if "soiltstep" in sections["phys"] and float(sections["phys"]["soiltstep"]) < 0.0:
                        self.error(f"WRF Noah-MP soiltstep = {sections['phys']['soiltstep']} must be >= 0.")

        # Additional microphysics / cumulus / PBL / surface / radiation options in [phys]
        # module_surface_driver.F: opt_thcnd is passed to the Noah LSM (sf_surface_physics = 2) only
        if self.has_opt("physics", "opt_thcnd"):
            opt_thcnd = self.get_opt("physics", "opt_thcnd", 1)
            if sf_surface == 2:
                if opt_thcnd not in (1, 2):
                    self.error(f"WRF opt_thcnd = {opt_thcnd} is not supported; CPPWRF supports 1 and 2.")
                elif opt_thcnd == 2:
                    sections.setdefault("phys", {})["opt_thcnd"] = 2
            elif opt_thcnd != 1:
                self.notice(f"Option &physics.opt_thcnd = {opt_thcnd}: no effect without Noah LSM (sf_surface_physics = 2).")

        # share/module_check_a_mundo.F:1446-1459: sst_update = 0 zeroes io_form_auxinput4 and auxinput4_interval*
        if self.get_opt("physics", "sst_update", 0) == 0:
            aux4_keys = ("io_form_auxinput4", "auxinput4_interval", "auxinput4_interval_y",
                         "auxinput4_interval_d", "auxinput4_interval_h", "auxinput4_interval_m",
                         "auxinput4_interval_s")
            aux4_nonzero = False
            for k in aux4_keys:
                n_k = 1 if k == "io_form_auxinput4" else max(1, max_dom)
                if any(v not in (0, None) for v in self.get_opt_list("time_control", k)[:n_k]):
                    aux4_nonzero = True
            if aux4_nonzero:
                self.notice("--- NOTE: sst_update is 0, setting io_form_auxinput4 = 0 and "
                            "auxinput4_interval = 0 for all domains")

        if not has_physics_suite:
            if self.has_opt("physics", "lagday") and (self.nml.get("physics", {}).get("tmn_update") or [0])[0] == 0:
                lagday = self.get_opt("physics", "lagday", 150)
                if lagday != 150:
                    self.notice(f"Option &physics.lagday = {lagday}: no effect with tmn_update = 0.")
            if (self.has_opt("physics", "tice2tsk_if2cold")
                    and (self.nml.get("physics", {}).get("fractional_seaice") or [0])[0] == 0):
                if self.get_opt("physics", "tice2tsk_if2cold", False):
                    self.notice("--- WARNING: You set tice2tsk_if2cold = .true.,  but fractional_seaice = 0; "
                                "tice2tsk_if2cold will have no effect on results.")

        # share/module_check_a_mundo.F:1775-1782: reset bl_mynn_edmf, bl_mynn_edmf_dd and bl_mynn_output when bl_pbl /= 5
        if bl_pbl != 5:
            for mk in ("bl_mynn_edmf", "bl_mynn_edmf_dd", "bl_mynn_output"):
                if self.has_opt("physics", mk):
                    vals = self.get_opt_list("physics", mk)[:max(1, self._max_dom)]
                    if any(v not in (0, None) for v in vals):
                        self.notice(f"Option &physics.{mk} = {vals}: reset to 0 when bl_pbl_physics /= 5 (check_a_mundo).")

        # share/module_check_a_mundo.F:1806-1821: icloud_bl = 1 requires MYNN PBL, else reset to 0;
        # phys/module_radiation_driver.F:1404 tests icloud_bl > 0
        if self.has_opt("physics", "icloud_bl"):
            icb = self.get_opt("physics", "icloud_bl", 1)
            if bl_pbl == 5:
                if icb == 0:
                    sections["phys"]["icloud_bl"] = 0
                elif isinstance(icb, int) and not isinstance(icb, bool) and icb < 0:
                    sections["phys"]["icloud_bl"] = 0
                    self.notice(f"Option &physics.icloud_bl = {icb}: set to 0 (radiation_driver tests icloud_bl > 0).")
                elif icb != 1:
                    self.notice(f"Option &physics.icloud_bl = {icb}: treated as 1 (radiation_driver tests icloud_bl > 0).")
            elif icb == 1:
                self.notice("Need MYNN PBL for icloud_bl = 1, resetting to 0")
            elif icb != 0:
                self.notice(f"Option &physics.icloud_bl = {icb}: no effect without MYNN PBL (bl_pbl_physics = 5).")

        # module_pbl_driver: scalar_pblmix > 0 mixes the 4-D scalars (Thompson's QNI, QNR, ...) with exch_h in
        # diff4d after the PBL scheme (not ported; mp_physics 0, 1, 2, 3, 4 and 6 have no 4-D scalars); MYNN turns it
        # off (check_a_mundo:2515-2530)
        scalar_pblmix = self.get_opt_list("physics", "scalar_pblmix")[:max(1, self._max_dom)]
        if any(isinstance(v, (int, float)) and not isinstance(v, bool) and v > 0 for v in scalar_pblmix):
            if bl_pbl == 5:
                self.notice("--- WARNING: MYNN is set to mix scalars, turning off scalar_pblmix")
            elif bl_pbl != 0 and mp_physics not in (0, 1, 2, 3, 4, 6):
                self.error("WRF scalar_pblmix = 1 (PBL mixing of the number concentrations with diff4d) is not "
                           "supported by CPPWRF.")
            else:
                self.notice(f"Option &physics.scalar_pblmix = {scalar_pblmix}: no effect (no PBL 4-D scalar mixing).")

        if self.has_opt("physics", "mp_tend_lim"):
            mp_tend_lim = self.get_opt("physics", "mp_tend_lim", 10.0)
            if float(mp_tend_lim) <= 0.0:
                self.error(f"WRF mp_tend_lim = {mp_tend_lim} must be > 0.")
            elif float(mp_tend_lim) != 10.0:
                sections.setdefault("phys", {})["mp_tend_lim"] = mp_tend_lim

        # mp_wsm6.F90:88-100 / module_mp_wdm6.F:2096-2108: hail for hail_opt == 1, graupel (0) for any other value
        if self.has_opt("physics", "hail_opt"):
            hail_opt = self.get_opt("physics", "hail_opt", 0)
            if hail_opt == 1:
                sections.setdefault("phys", {})["hail_opt"] = 1
            elif hail_opt != 0:
                self.notice(f"Option &physics.hail_opt = {hail_opt}: treated as 0 (graupel; WRF enables hail only "
                            "for hail_opt = 1).")

        if self.has_opt("physics", "use_mp_re"):
            use_mp_re = self.get_opt("physics", "use_mp_re", 1)
            if use_mp_re not in (0, 1):
                self.error(f"WRF use_mp_re = {use_mp_re} is not supported; CPPWRF supports 0 and 1.")
            elif use_mp_re != 1:
                sections.setdefault("phys", {})["use_mp_re"] = use_mp_re

        # do_radar_ref = 1: REFL_10CM from WSM6 / Thompson at the history steps (0 with Kessler or without
        # microphysics); REFD_MAX stays 0 without nwp_diagnostics, as in WRF
        if self.has_opt("physics", "do_radar_ref"):
            do_radar_ref = self.get_opt("physics", "do_radar_ref", 0)
            if do_radar_ref not in (0, 1):
                self.error(f"WRF do_radar_ref = {do_radar_ref} is not supported; CPPWRF supports 0 and 1.")
            elif do_radar_ref == 1:
                sections.setdefault("phys", {})["do_radar_ref"] = 1

        # cu_rad_feedback (max_domains): phy_init's icloud_cu puts KF's (2) or the Grell schemes' (1) clouds into
        # the radiation; with Tiedtke / New Tiedtke icloud_cu = 0 (no effect). Nests: [d0N] phys_cu_rad_feedback
        if bool(self.get_dom_opt("physics", "cu_rad_feedback", 0, False)):
            sections.setdefault("phys", {})["cu_rad_feedback"] = True
        # bmj_rad_feedback (max_domains): BMJ's convective clouds (CCLDFRA, QCCONV, QICONV, CONVCLD; BMJDRV) and their
        # use in the radiation (module_radiation_driver.F:1578, cu_physics == BMJSCHEME); other schemes ignore it.
        # The radiation adds QCCONV / QICONV to moist(P_QC) / moist(P_QI): a scheme without cloud water and ice
        # (mp_physics 0, 1) would change WRF's placeholder scalar, not ported
        for d in range(max(1, self._max_dom)):
            if not bool(self.get_dom_opt("physics", "bmj_rad_feedback", d, False)):
                continue
            if self.get_dom_opt("physics", "cu_physics", d, 0) != 2:
                self.notice(f"Option &physics.bmj_rad_feedback = .true. on domain {d + 1}: used by BMJ (cu_physics "
                            "= 2) only, no effect.")
                continue
            if d == 0:
                sections.setdefault("phys", {})["bmj_rad_feedback"] = True
            radiation = (self.get_dom_opt("physics", "ra_lw_physics", d, 0) != 0 or
                         self.get_dom_opt("physics", "ra_sw_physics", d, 0) != 0)
            if radiation and self.get_dom_opt("physics", "mp_physics", d, 0) in (0, 1):
                self.error(f"WRF bmj_rad_feedback = .true. with the radiation and mp_physics = "
                           f"{self.get_dom_opt('physics', 'mp_physics', d, 0)} on domain {d + 1} is not supported "
                           "(BMJ's cloud water and ice go into the radiation's QC / QI, which this scheme lacks).")
        # the Dudhia shortwave with the Grell-Freitas clouds (icloud_cu = 1): wrf.exe writes NaN cloud fractions
        # (V1 inputs, 20 min); not reproducible, so not supported
        if self.get_opt("physics", "ra_sw_physics", 0) == 1:
            for d in range(max(1, self._max_dom)):
                if (bool(self.get_dom_opt("physics", "cu_rad_feedback", d, False))
                        and self.get_dom_opt("physics", "cu_physics", d, 0) in (3, 5)):
                    scheme = ("Grell-Freitas" if self.get_dom_opt("physics", "cu_physics", d, 0) == 3
                              else "Grell-3D")  # Grell-3D: the same icloud_cu = 1 clouds (unproven, also rejected)
                    self.error(f"WRF cu_rad_feedback with {scheme} cumulus and the Dudhia shortwave (ra_sw_physics = "
                               f"1) on domain {d + 1} is not supported (wrf.exe writes NaN cloud fractions there).")
                    break

        # Grell-3D (cu_physics = 5): cugd_avedx 1 or 3 (G3DRV's high-resolution branch for > 1, sub_spread
        # 1/(cugd_avedx**2 - 1); 1 and 3 ported); the ensemble sizes are G3DRV's constants (WRF's defaults)
        if any(self.get_dom_opt("physics", "cu_physics", d, 0) == 5 for d in range(max(1, self._max_dom))):
            avedx = self.get_opt("physics", "cugd_avedx", 1)
            if avedx not in (1, 3):
                self.error(f"WRF cugd_avedx = {avedx} is not supported with Grell-3D (cu_physics = 5); CPPWRF "
                           "supports 1 and 3.")
            elif avedx != 1:
                sections.setdefault("phys", {})["cugd_avedx"] = avedx
            for key, dflt in (("maxiens", 1), ("maxens", 3), ("maxens2", 3), ("maxens3", 16), ("ensdim", 144)):
                if self.get_opt("physics", key, dflt) != dflt:
                    self.error(f"WRF {key} = {self.get_opt('physics', key, dflt)} is not supported with Grell-3D "
                               f"(cu_physics = 5); CPPWRF supports the default {dflt}.")
        else:
            for key, dflt in (("cugd_avedx", 1), ("maxiens", 1), ("maxens", 3), ("maxens2", 3),
                              ("maxens3", 16), ("ensdim", 144)):
                if self.has_opt("physics", key):
                    v = self.get_opt("physics", key, dflt)
                    if v != dflt:
                        self.notice(f"Option &physics.{key} = {v}: no effect without Grell-3D (cu_physics = 5).")
        for d in range(max(1, self._max_dom)):
            if self.get_dom_opt("physics", "cu_physics", d, 0) == 10:
                self.error(f"WRF cu_physics = 10 (KF-CuP, module_cu_kfcup.F) on domain {d + 1} is not ported; "
                           "use cu_physics = 1 (Kain-Fritsch) or 11 (multi-scale Kain-Fritsch).")
            if self.get_dom_opt("physics", "cu_physics", d, 0) == 99:
                self.error(f"WRF cu_physics = 99 (old Kain-Fritsch, module_cu_kf.F) on domain {d + 1} is not ported; "
                           "use cu_physics = 1 (Kain-Fritsch).")
            if self.get_dom_opt("physics", "cu_physics", d, 0) == 93:
                self.error(f"WRF cu_physics = 93 (Grell-Devenyi, module_cu_gd.F) on domain {d + 1} is not ported; "
                           "use cu_physics = 5 (Grell-3D) or 3 (Grell-Freitas).")
                break

        if self.has_opt("physics", "ishallow"):
            # module_cu_gfl_wrf / module_cu_g3: the shallow plume runs for ishallow == 1 only; the other ported schemes
            # ignore it
            if self.get_opt("physics", "ishallow", 0) == 1:
                sections.setdefault("phys", {})["ishallow"] = 1

        # check_a_mundo (L1390-1398, L2198-2239): MSKF (cu_physics = 11) first sets cu_rad_feedback(d) = .true. and
        # icloud = 1; next, any domain with cu_rad_feedback = .true. gets cu_diag = 1 if domain 1's cu_physics is
        # GF (3), G3 (5) or GD (93), else 0; finally cu_diag = 1 requires GF, G3, GD or KF-CuP on that domain
        cu_diags = list(self.get_opt_list("physics", "cu_diag")[:max(1, self._max_dom)])
        cu_diags += [0] * (max(1, self._max_dom) - len(cu_diags))
        cu1 = self.get_dom_opt("physics", "cu_physics", 0, 0)
        for d in range(len(cu_diags)):
            cu_d = self.get_dom_opt("physics", "cu_physics", d, 0)
            rad_fb = (self.get_dom_opt("physics", "cu_rad_feedback", d, False, fallback_d0=False) is True
                      or cu_d == 11)
            if rad_fb:
                cu_diags[d] = 1 if cu1 in (3, 5, 93) else 0
        for d, cu_diag in enumerate(cu_diags):
            if cu_diag == 1 and self.get_dom_opt("physics", "cu_physics", d, 0) not in (3, 5):
                self.error(f"WRF cu_diag = 1 on domain {d + 1} requires Grell-Freitas or Grell-3D cumulus "
                           "(cu_physics = 3 or 5); wrf.exe stops ('--- ERROR: Using cu_diag=1 requires use of one "
                           "of the following CU schemes:').")

        if self.has_opt("physics", "clos_choice"):
            clos_choice = self.get_opt("physics", "clos_choice", 0)
            if not isinstance(clos_choice, int) or clos_choice > 16:  # > 16 reads past xf_ens (also in WRF)
                self.error(f"WRF clos_choice = {clos_choice} is not supported; CPPWRF supports up to 16.")
            elif clos_choice != 0:
                sections.setdefault("phys", {})["clos_choice"] = clos_choice

        if self.has_opt("physics", "kfeta_trigger"):
            kfeta_trigger = self.get_opt("physics", "kfeta_trigger", 1)
            if kfeta_trigger not in (1, 3):
                self.error(f"WRF kfeta_trigger = {kfeta_trigger} is not supported; CPPWRF supports 1 and 3.")
            elif kfeta_trigger != 1:
                sections.setdefault("phys", {})["kfeta_trigger"] = kfeta_trigger

        if self.has_opt("physics", "convtrans_avglen_m"):
            convtrans = self.get_opt("physics", "convtrans_avglen_m", 30.0)
            if float(convtrans) <= 0.0:
                self.error(f"WRF convtrans_avglen_m = {convtrans} must be > 0.")
            elif float(convtrans) != 30.0:
                sections.setdefault("phys", {})["convtrans_avglen_m"] = convtrans
            # convtrans_prep (cu_diag = 1: Grell-Freitas, Grell-3D): stepave = convtrans_avglen_m*60./dt, then MOD(ktau, stepave)
            # divides by zero when stepave is 0 (WRF stops with a floating-point exception)
            dts = [dt]
            for d in range(1, max(1, self._max_dom)):
                pid = self.get_dom_opt("domains", "parent_id", d, 0, fallback_d0=False)
                ratio = self.get_dom_opt("domains", "parent_time_step_ratio", d, 1, fallback_d0=False)
                dts.append(dts[pid - 1] / float(ratio) if isinstance(pid, int) and 1 <= pid <= d else dt)
            for d, dt_d in enumerate(dts):
                # with the adaptive time step convtrans_prep decides by the time (no MOD)
                if self.get_opt("domains", "use_adaptive_time_step", False):
                    break
                if self.get_dom_opt("physics", "cu_physics", d, 0) in (3, 5) and int(float(convtrans) * 60.0 / dt_d) < 1:
                    self.error(f"WRF convtrans_avglen_m = {convtrans} is shorter than domain {d + 1}'s time step "
                               f"({dt_d} s): WRF's convtrans_prep divides by zero (MOD(ktau, 0)).")

        if self.has_opt("physics", "ysu_topdown_pblmix"):
            ysu_td = self.get_opt("physics", "ysu_topdown_pblmix", 1)
            if ysu_td not in (0, 1):
                self.error(f"WRF ysu_topdown_pblmix = {ysu_td} is not supported; CPPWRF supports 0 and 1.")
            elif ysu_td != 1:
                sections.setdefault("phys", {})["ysu_topdown_pblmix"] = ysu_td

        if self.has_opt("physics", "rdmaxalb"):
            rdmaxalb = self.get_opt("physics", "rdmaxalb", True)
            if not bool(rdmaxalb):
                sections.setdefault("phys", {})["rdmaxalb"] = False
        # usemonalb (one value for all domains): phy_init's landuse_init keeps the wrfinput ALBBCK (real.exe's
        # monthly ALBEDO12M at the start date) and takes SNOALB at snow-covered points, for every LSM; Noah's SFLX
        # keeps ALBBCK. rdlai2d: Noah's LAI from the input (real.exe's LAI12M, wrflowinp) instead of the table.
        usemonalb, rdlai2d = self.get_opt("physics", "usemonalb", False), self.get_opt("physics", "rdlai2d", False)
        if case_name == "real" and bool(usemonalb):
            sections.setdefault("phys", {})["usemonalb"] = True
        if any(v in (2, 3) for v in self.get_opt_list("physics", "sf_surface_physics")[:max(1, self._max_dom)]) \
                and bool(rdlai2d):
            sections.setdefault("phys", {})["rdlai2d"] = True

        # surface fluxes (surface layer, LSM and the diffusion's surface flux), cloud fractions in RRTMG
        isfflx = self.get_opt("physics", "isfflx", 1)
        if isfflx not in (0, 1):
            self.error(f"WRF isfflx = {isfflx} is not supported; CPPWRF supports 0 and 1.")
        elif isfflx != 1 and (has_physics_suite or diff_opt == 2):  # used by these only
            sections.setdefault("phys", {})["isfflx"] = isfflx
        # isfflx 0 skips the LSMs (module_surface_driver.F:2622), the only writers of CHKLOWQ, an uninitialised
        # i1 array of solve_em that MYJPBL reads for the surface moisture flux (module_bl_myjpbl.F:548, 576)
        if isfflx == 0 and any(v in (2, 4) for v in self.get_opt_list("physics", "bl_pbl_physics")):
            self.error("WRF isfflx = 0 with bl_pbl_physics = 2 (MYJ) or 4 (QNSE) is not supported: WRF's MYJ and QNSE "
                       "PBLs read CHKLOWQ, which only the land surface schemes set and isfflx = 0 skips (uninitialised "
                       "memory).")

        icloud = self.get_opt("physics", "icloud", 1)
        # check_a_mundo (module_check_a_mundo.F:1390-1398): MSKF (cu_physics = 11) on any domain sets icloud = 1
        # and cu_rad_feedback = .true., one icloud value for every domain (a nest without cumulus included)
        mskf = any(self.get_dom_opt("physics", "cu_physics", d, 0) == 11 for d in range(max(1, self._max_dom)))
        if mskf:
            if icloud != 1 or any(
                    self.get_dom_opt("physics", "cu_physics", d, 0) == 11
                    and not self.get_dom_opt("physics", "cu_rad_feedback", d, False, fallback_d0=False)
                    for d in range(max(1, self._max_dom))):
                self.notice("--- NOTE: cu_physics is 11, setting icloud = 1 and cu_rad_feedback = T")
        elif icloud not in (0, 1):
            self.error(f"WRF icloud = {icloud} is not supported; CPPWRF supports icloud 0 and 1.")
        elif (ra_lw != 0 or ra_sw != 0) and icloud != 1:
            sections.setdefault("phys", {})["icloud"] = icloud

        if self.has_opt("physics", "cldovrlp"):
            cldovrlp = self.get_opt("physics", "cldovrlp", 2)
            # 0: RRTMG without clouds (mcica_subcol_lw/_sw return at once); wrf.exe stops for values outside 0..5
            if cldovrlp not in (0, 1, 2, 3, 4, 5):
                self.error(f"WRF cldovrlp = {cldovrlp} is not supported; WRF's values are 0..5.")
            elif cldovrlp != 2:
                sections.setdefault("phys", {})["cldovrlp"] = cldovrlp

        # module_ra_rrtmg_lw.F:2218-2233 / module_ra_rrtmg_sw.F:1523-1538: idcor == 1 uses latitude-dependent
        # decorrelation length; any other value uses constant Zo_default = 2500 m (as idcor = 0)
        if self.has_opt("physics", "idcor"):
            idcor = self.get_opt("physics", "idcor", 0)
            if idcor == 1:
                sections.setdefault("phys", {})["idcor"] = 1
            elif idcor != 0:
                self.notice(f"Option &physics.idcor = {idcor}: treated as 0 (constant decorrelation length "
                            "Zo_default = 2500 m; WRF tests idcor == 1).")

        # share/module_check_a_mundo.F:2948-2962: without RRTMG LW or SW on domain 1, WRF resets o3input = 0
        if self.has_opt("physics", "o3input"):
            o3input = self.get_opt("physics", "o3input", 2)
            if ra_lw != 4 and ra_sw != 4:
                if o3input != 0:
                    self.notice("--- NOTE: RRTMG radiation is not used, setting:  o3input=0 to avoid data "
                                "pre-processing")
                if ra_lw != 0 or ra_sw != 0:
                    sections.setdefault("phys", {})["o3input"] = 0
            elif o3input not in (0, 2):
                self.error(f"WRF o3input = {o3input} is not supported; CPPWRF supports 0 and 2.")
            elif o3input != 2:
                sections.setdefault("phys", {})["o3input"] = o3input

        # share/module_check_a_mundo.F:974-1004 & radiation_driver: CAM GHG tables are used only for ghg_input == 1
        # (and with radiation on); any other value uses default trace gases (as ghg_input = 0)
        if self.has_opt("physics", "ghg_input"):
            ghg_input = self.get_opt("physics", "ghg_input", 1)
            if ghg_input != 1:
                if ra_lw != 0 or ra_sw != 0:
                    sections.setdefault("phys", {})["ghg_input"] = 0
                if ghg_input != 0:
                    self.notice(f"Option &physics.ghg_input = {ghg_input}: treated as 0 (default trace gases; "
                                "WRF enables CAM GHG tables only for ghg_input = 1).")

        if self.has_opt("physics", "aer_opt"):
            aer_opt = self.get_opt("physics", "aer_opt", 0)
            if aer_opt != 0:
                self.error(f"WRF aer_opt = {aer_opt} is not supported; CPPWRF supports aer_opt = 0 only.")

        # urban canopy: the single-layer UCM (sf_urban_physics = 1, module_sf_urban.F) with the Noah LSM on one domain,
        # URBPARM.TBL (use_wudapt_lcz = 0) or URBPARM_LCZ.TBL (1); BEP (2), BEP+BEM (3), slucm_distributed_drag, nests
        # and restarts with the UCM are not ported (src/phys/sf_urban)
        sf_urban = self.get_opt("physics", "sf_urban_physics", 0)
        if sf_urban not in (0, 1):
            self.error(f"WRF sf_urban_physics = {sf_urban} ({'BEP' if sf_urban == 2 else 'BEP+BEM' if sf_urban == 3 else 'unknown'}"
                       f" urban canopy) is not supported by CPPWRF; CPPWRF supports 0 and 1 (single-layer UCM).")
        elif sf_urban == 1:
            sfs = self.get_opt("physics", "sf_surface_physics", 0)
            lcz = self.get_opt("physics", "use_wudapt_lcz", 0)
            drag = self.get_opt("physics", "slucm_distributed_drag", False)
            ok = True
            if sfs != 2:
                self.error(f"WRF sf_urban_physics = 1 with sf_surface_physics = {sfs} is not supported by CPPWRF; the "
                           "single-layer UCM is ported with the Noah LSM (sf_surface_physics = 2) only.")
                ok = False
            if max(1, self._max_dom) > 1:
                if lcz:
                    # the nest's FRC_URB2D is the parent cell's (interp_fcnm): proven with the old URBPARM classes only
                    self.error("WRF sf_urban_physics = 1 with nests and use_wudapt_lcz = 1 is not supported by CPPWRF.")
                    ok = False
                else:
                    # urban_var_init on the parent after the feedback (suite case UCN3)
                    self.warn("WRF sf_urban_physics = 1 with nests: CPPWRF matches WRF in FP64 only (the FP32 build "
                              "refuses it: no real*4 reference).")
            if drag:
                # check_a_mundo stops slucm_distributed_drag with use_wudapt_lcz = 1
                self.error("WRF slucm_distributed_drag = .true. (distributed urban drag of the UCM) is not supported "
                           "by CPPWRF." + (" (wrf.exe also stops: slucm_distributed_drag cannot work with "
                                           "use_wudapt_lcz)" if lcz == 1 else ""))
                ok = False
            if lcz not in (0, 1):
                self.error(f"WRF use_wudapt_lcz = {lcz} is not supported; CPPWRF supports 0 and 1.")
                ok = False
            if self.get_opt("time_control", "restart", False):
                self.error("WRF restart = .true. with sf_urban_physics = 1 is not supported by CPPWRF (the UCM "
                           "restart state is not ported).")
                ok = False
            if ok:
                sections.setdefault("phys", {})["sf_urban_physics"] = 1
                if lcz == 1:
                    sections["phys"]["use_wudapt_lcz"] = 1

        # lake model: sf_lake_physics = 1 (phys/module_sf_lake.F, src/phys/sf_lake) with Noah or Noah-MP on one
        # real-data domain with a fixed time step; lakeini's options use_lakedepth (0, 1), lakedepth_default and
        # lake_min_elev. The model also stops on inputs it cannot reproduce (LAKEFLAG = 0, LAKE_DEPTH from WPS with
        # use_lakedepth = 1). SST update, skin SST and fractional sea ice with the lake (their lake branches in
        # surface_driver), nests (the lake fields' nest interpolation) and the adaptive time step are not ported
        lake_vals = self.get_opt_list("physics", "sf_lake_physics")[:max(1, self._max_dom)] or [0]
        lake = lake_vals[0]
        if any(v not in (0, 1) for v in lake_vals):
            self.error(f"WRF sf_lake_physics = {lake_vals} is not supported by CPPWRF; CPPWRF supports 0 and 1 "
                       "(the CLM lake model).")
        elif any(v == 1 for v in lake_vals):
            ok = True
            sfs = self.get_opt("physics", "sf_surface_physics", 0)
            if max(1, self._max_dom) > 1:
                # nests: proven with the same lake options on every domain (lakeini on the parent after the feedback)
                nd = self._max_dom
                # (a domain without a value has the Registry default, as in WRF's namelist read)
                diff = [key for key, dflt in (("sf_lake_physics", 0), ("use_lakedepth", 1), ("lakedepth_default", 50.0),
                                              ("lake_min_elev", 5.0))
                        if len({float(v) for v in (list(self.get_opt_list("physics", key))[:nd] + [dflt] * nd)[:nd]}) > 1]
                if diff:
                    self.error(f"WRF {', '.join(diff)} differing between the domains with the lake model and nests is "
                               "not supported by CPPWRF (proven with the same lake options on every domain only).")
                    ok = False
                else:
                    self.warn("WRF sf_lake_physics = 1 with nests: CPPWRF matches WRF in FP64 only (the FP32 build "
                              "refuses it: no real*4 reference).")
            if lake != 1:
                ok = False
            if sfs not in (2, 4):
                self.error(f"WRF sf_lake_physics = 1 with sf_surface_physics = {sfs} is not supported by CPPWRF; the "
                           "lake model is ported with Noah (2) and Noah-MP (4).")
                ok = False
            for key in ("sst_update", "sst_skin", "fractional_seaice"):
                kv = self.get_opt("physics", key, 0)
                if kv not in (0, False):
                    self.error(f"WRF sf_lake_physics = 1 with {key} = {kv} is not supported by CPPWRF (the lake "
                               "branches of the surface driver's SST update / sea ice are not ported).")
                    ok = False
            if self.get_opt("domains", "use_adaptive_time_step", False):
                self.error("WRF sf_lake_physics = 1 with use_adaptive_time_step is not supported by CPPWRF.")
                ok = False
            uld = self.get_opt("physics", "use_lakedepth", 1)
            if uld not in (0, 1):
                self.error(f"WRF use_lakedepth = {uld} is not supported; CPPWRF supports 0 and 1.")
                ok = False
            if ok:
                ph = sections.setdefault("phys", {})
                ph["sf_lake_physics"] = 1
                ph["use_lakedepth"] = uld
                ph["lakedepth_default"] = float(self.get_opt("physics", "lakedepth_default", 50.0))
                ph["lake_min_elev"] = float(self.get_opt("physics", "lake_min_elev", 5.0))
        else:
            # sf_lake_physics = 0: WRF reads lakeini's options only with the lake model (bl_init, surface_driver)
            for key, dflt in (("use_lakedepth", 1), ("lakedepth_default", 50.0), ("lake_min_elev", 5.0)):
                if self.has_opt("physics", key):
                    val = self.get_opt("physics", key, dflt)
                    if val != dflt:
                        self.notice(f"Option &physics.{key} = {val}: no effect with sf_lake_physics = 0.")

        # terrain options (src/phys/driver/topo.hpp): topo_wind 1 / 2 (start_em's CTOPO / CTOPO2 for YSU), slope_rad
        # = 1 (surface_driver's TOPO_RAD_ADJ_DRVR) and topo_shading = 1 (pre_radiation_driver's toposhad, shadlen) on
        # a real-data domain without nests; slope_rad and topo_shading with a fixed time step
        tw = self.get_opt_list("physics", "topo_wind")[:max(1, self._max_dom)] or [0]
        sr = self.get_opt_list("physics", "slope_rad")[:max(1, self._max_dom)] or [0]
        ts = self.get_opt_list("physics", "topo_shading")[:max(1, self._max_dom)] or [0]
        terrain_ok = True
        for key, vals, allowed in (("topo_wind", tw, (0, 1, 2)), ("slope_rad", sr, (0, 1)), ("topo_shading", ts, (0, 1))):
            if any(v not in allowed for v in vals):
                self.error(f"WRF {key} = {vals} is not supported; WRF's values are {', '.join(map(str, allowed))}.")
                terrain_ok = False
        if any(v != 0 for v in tw + sr + ts):
            if max(1, self._max_dom) > 1:
                # nests: proven with the same values on every domain (a domain without a value has the Registry
                # default: 0, shadlen 25000)
                nd = self._max_dom
                diff = [k for k, dflt in (("topo_wind", 0), ("slope_rad", 0), ("topo_shading", 0), ("shadlen", 25000.))
                        if len({float(v) for v in (list(self.get_opt_list("physics", k)) + [dflt] * nd)[:nd]}) > 1]
                if diff:
                    self.error(f"WRF {', '.join(diff)} differing between the domains with nests is not supported by "
                               "CPPWRF (proven with the same values on every domain only).")
                    terrain_ok = False
                else:
                    self.warn("WRF topo_wind / slope_rad / topo_shading with nests: CPPWRF matches WRF in FP64 only "
                              "(the FP32 build refuses them: no real*4 reference).")
            if case_name != "real":
                self.error("WRF topo_wind / slope_rad / topo_shading are ported for real-data runs only.")
                terrain_ok = False
            if (sr[0] != 0 or ts[0] != 0) and self.get_opt("domains", "use_adaptive_time_step", False):
                self.error("WRF slope_rad / topo_shading with use_adaptive_time_step are not supported by CPPWRF.")
                terrain_ok = False
            if terrain_ok:
                ph = sections.setdefault("phys", {})
                if tw[0] != 0:
                    ph["topo_wind"] = tw[0]
                if sr[0] != 0:
                    ph["slope_rad"] = sr[0]
                if ts[0] != 0:
                    ph["topo_shading"] = ts[0]
                    if self.has_opt("physics", "shadlen"):
                        shadlen = float(self.get_opt("physics", "shadlen", 25000.))
                        if not shadlen > 0.0:  # the model refuses it too (suite.cpp)
                            self.error(f"WRF shadlen = {shadlen} with topo_shading = 1 is not supported (> 0 only).")
                        ph["shadlen"] = shadlen
        if all(v == 0 for v in ts) and self.has_opt("physics", "shadlen"):
            shadlen = float(self.get_opt("physics", "shadlen", 25000.))
            if shadlen != 25000.0:
                self.notice(f"Option &physics.shadlen = {shadlen}: no effect with topo_shading = 0.")

        for unsup_key, desc in UNSUPPORTED_DYNAMICS_SWITCHES.items():
            if self.has_opt("dynamics", unsup_key):
                val = self.get_opt("dynamics", unsup_key, 0)
                if val not in (0, False):
                    self.error(f"WRF {unsup_key} = {val} ({desc}) is not supported by CPPWRF.")

        # nest options with per-domain values that are not ported (every domain's value is checked)
        for group, key, default, desc in (("domains", "interp_method_type", 2, "nest interpolation other than SINT"),
                                          ("domains", "nest_interp_coord", 0, "isobaric nest interpolation"),
                                          ("time_control", "input_from_hires", False, "high-resolution nest terrain")):
            for val in self.get_opt_list(group, key):
                if val != default:
                    self.error(f"WRF {key} = {val} ({desc}) is not supported by CPPWRF.")
        # nests open at t = 0 and run to the end of domain 1 (no delayed or early-ending nests); a domain without an
        # entry has the Registry default (WRF's namelist read), not domain 1's value
        for key in ("start_year", "start_month", "start_day", "start_hour", "start_minute", "start_second",
                    "end_year", "end_month", "end_day", "end_hour", "end_minute", "end_second"):
            vals = [self.domain_date_part(key, d) for d in range(max(1, self._max_dom))]
            if len(set(vals)) > 1:
                self.error(f"WRF {key} = {vals}: nests with their own start or end time are not supported (a "
                           f"missing entry is WRF's Registry default {REGISTRY_DEFAULTS[key][1]}).")
        # set_timekeeping: run_* sets domain 1's stop time only; a nest stops at its end_* date (and its feedback ends)
        if self._max_dom > 1 and sections["run"].get("run_time", 0) > 0:
            try:
                stop1 = self.domain_date("start", 0) + datetime.timedelta(seconds=sections["run"]["run_time"])
                for d in range(1, self._max_dom):
                    end_d = self.domain_date("end", d)
                    if end_d < stop1:
                        self.error(f"WRF end date of domain {d + 1} ({end_d}) is before domain 1's stop time ({stop1}, "
                                   "start + run_*): WRF stops the nest there (run_* sets domain 1's stop time only); "
                                   "nests that end before domain 1 are not supported.")
                        break
            except ValueError as e:
                self.error(f"Could not compute the nests' end dates: {e}")

        for (group, key), (default, desc) in DEFAULT_ONLY_OPTIONS.items():
            for val in self.get_opt_list(group, key)[:max(1, self._max_dom)]:
                if val != default:
                    self.error(f"WRF {key} = {val} ({desc}) is not supported by CPPWRF.")
                    break
        # module_diagnostics_driver: noahmp_output = 3 adds the AC* Noah-MP accumulations to the history output
        if self.get_opt("noah_mp", "noahmp_output", 1) == 3 and 4 in self.get_opt_list("physics", "sf_surface_physics"):
            self.error("WRF noahmp_output = 3 (Noah-MP AC* accumulation outputs) is not supported by CPPWRF.")
        for group, key in SAME_ON_ALL_DOMAINS:
            vals = self.get_opt_list(group, key)[:max(1, self._max_dom)]
            if len(set(vals)) > 1:
                self.error(f"WRF {key} = {vals}: CPPWRF uses one value for all domains.")

        # every domain's value: sf_lake_physics, topo_wind, shalwater_z0, ... are max_domains options in the Registry
        for unsup_key, desc in UNSUPPORTED_PHYSICS_SWITCHES.items():
            grp = UNSUPPORTED_SWITCH_GROUPS.get(unsup_key, "physics")
            for val in self.get_opt_list(grp, unsup_key)[:max(1, self._max_dom)]:
                if val not in (0, False):
                    self.error(f"WRF &{grp}.{unsup_key} = {val} ({desc}) is not supported by CPPWRF.")
                    break

        # grav_settling (max_domains, 0; 1, 2): fog water deposition, module_sf_fogdes.F in the surface driver (VDFG,
        # DFGDP into RAINBL) and module_bl_fogdes.F in the PBL driver (qc settling into RQCBLTEN); both read qc_curr
        gs_vals = self.get_opt_list("physics", "grav_settling")[:max(1, self._max_dom)] or [0]
        if mp_physics == 28:
            if any(v != 0 for v in gs_vals):
                # check_a_mundo:2477-2490 resets any non-zero grav_settling to 0 for mp_physics == 28
                self.notice(f"--- NOTE: mp_physics == 28, already has gravitational fog settling; resetting "
                            f"grav_settling to 0 (Option &physics.grav_settling = {gs_vals}: reset to 0).")
        elif any(v not in (0, 1, 2) for v in gs_vals):
            self.error(f"WRF grav_settling = {gs_vals} is not supported; WRF's values are 0, 1 and 2.")
        elif any(v != gs_vals[0] for v in gs_vals):
            self.error(f"WRF grav_settling with different values per domain ({gs_vals}) is not supported by CPPWRF.")
        elif gs_vals[0] != 0:
            if "phys" not in sections or mp_physics == 0 or bl_pbl == 0 or sf_sfclay == 0:
                self.error("WRF grav_settling > 0 needs a microphysics scheme with qc, a PBL scheme and a surface "
                           "layer in CPPWRF.")
            else:
                sections["phys"]["grav_settling"] = gs_vals[0]

        if self.has_opt("bdy_control", "spec_bdy_width"):
            spec_bdy = self.get_opt("bdy_control", "spec_bdy_width", 5)
            # (nests too: domain 1 reads its wrfbdy_d01 with 5 points, real_case.cpp, lateral_bc.cpp)
            if case_name == "real" and spec_bdy != 5:
                self.error(f"WRF spec_bdy_width = {spec_bdy} is not supported; CPPWRF requires spec_bdy_width = 5.")
        # lbc_fcx_gcx (dyn_em/module_bc_em.F:1320): CPPWRF's relaxation weights assume spec_exp = 0
        spec_exp = self.get_opt("bdy_control", "spec_exp", 0.0)
        if float(spec_exp) != 0.0:
            self.error(f"WRF spec_exp = {spec_exp} is not supported; CPPWRF requires spec_exp = 0.")
        # with specified = .true. WRF sets spec_zone = 1, relax_zone = spec_bdy_width - 1
        # (share/module_check_a_mundo.F:248-250); otherwise the namelist values are used
        spec_zone = self.get_opt("bdy_control", "spec_zone", 1)
        relax_zone = self.get_opt("bdy_control", "relax_zone", 4)
        if not specified and (spec_zone != 1 or relax_zone != 4):
            self.error(f"WRF spec_zone = {spec_zone}, relax_zone = {relax_zone} are not supported; "
                       "CPPWRF requires spec_zone = 1 and relax_zone = 4.")

        # 12. Output Section [output]
        self.translate_nwp_diagnostics(sections, has_physics_suite)
        sections["output"] = {}
        # maybe_remove_colons (share/module_io_domain.F:468): ':' -> '_' in the wrfout / wrfrst file names
        if self.get_opt("time_control", "nocolons", False):
            self.error("WRF nocolons = .true. is not supported (CPPWRF's file names keep the colons).")
        # the history, input and boundary files are NetCDF (io_form 2); other forms write or read other files
        for k in ("io_form_history", "io_form_input", "io_form_boundary"):
            if self.get_opt("time_control", k, 2) != 2:
                self.error(f"WRF {k} = {self.get_opt('time_control', k, 2)} is not supported; CPPWRF reads and "
                           "writes NetCDF (2).")
        if case_name.startswith("em_") and self.namelist_path:
            # ideal cases: the history / restart files take WRF's namelist values (radt, cudt, iofields, ...)
            sections["output"]["wrf_namelist"] = os.path.abspath(self.namelist_path)
        elif self.namelist_path and self._real_nml and \
                os.path.realpath(self.namelist_path) != os.path.realpath(self._real_nml):
            # the model reads the output options and global attributes from real.dir's namelist.input unless told
            # otherwise: with another input directory they come from the translated namelist, as in wrf.exe
            sections["output"]["wrf_namelist"] = os.path.abspath(self.namelist_path)
        self.check_history_stream()
        dt_val = float(sections["time"]["dt"])
        self.translate_output_diagnostics(sections, dt_val, has_physics_suite)
        self.translate_level_diags(sections, dt_val, has_physics_suite)
        if sections["time"].get("adaptive"):  # the history alarm by time (time.history_interval_s)
            out_interval = 10**9
        else:
            out_interval = self.history_steps(0, dt_val, max(1, round(float(total_s) / dt_val)))

        diag_interval = 1 if (out_interval == 1 or case_name in ("hill2d",)) else min(10, out_interval)
        sections["output"]["diag_interval"] = diag_interval
        sections["output"]["out_interval"] = out_interval

        if self.output_format and (self.output_format != "native" or case_name in ("hill2d", "quarter_ss")):
            sections["output"]["format"] = self.output_format

        # 13. Restart Section [restart]
        restart_on = self.get_opt("time_control", "restart", False)
        if restart_on:
            # WRF counts run_* from the restart time; CPPWRF resumes with run.restart_file and run.run_time
            # counted from the simulation start
            self.error("WRF restart = .true. is not translated: resume CPPWRF with --set run.restart_file=<wrfrst file> "
                       "and run.run_time counted from the simulation start.")
        # restart files are written whenever the restart interval > 0 (Registry default 0), whatever restart is;
        # set_timekeeping (share/set_timekeeping.F:395-410): restart_interval_m (restart_interval when 0) plus
        # restart_interval_d, _h and _s, one interval (WRFU_TimeIntervalSet(D=, H=, M=, S=))
        restart_m = self.get_opt("time_control", "restart_interval_m", 0) or \
            self.get_opt("time_control", "restart_interval", 0)
        restart_s = 86400 * (self.get_opt("time_control", "restart_interval_d", 0) or 0) + \
            3600 * (self.get_opt("time_control", "restart_interval_h", 0) or 0) + 60 * (restart_m or 0) + \
            (self.get_opt("time_control", "restart_interval_s", 0) or 0)
        for unit_key in ("restart_begin", "restart_begin_s", "restart_begin_m", "restart_begin_h", "restart_begin_d",
                         "restart_begin_y"):
            if self.get_opt("time_control", unit_key, 0):
                self.error(f"WRF {unit_key} is not supported; use restart_interval (minutes).")
        # main/module_wrf_top.F:416: WRF also writes a restart file of the initial state
        if self.get_opt("time_control", "write_restart_at_0h", False):
            self.error("WRF write_restart_at_0h = .true. is not supported.")
        if restart_s > 0:
            # the restart file of every domain (med_restart_out, output_restart) in NetCDF, named by rst_outname
            io_form_rst = self.get_opt("time_control", "io_form_restart", 2)
            if io_form_rst != 2:
                self.error(f"WRF io_form_restart = {io_form_rst} is not supported; CPPWRF writes NetCDF (2).")
            self.check_outname("rst_outname", "wrfrst_d<domain>_<date>")
            # nests: med_restart_out writes every domain when d01's restart alarm rings (each domain's own alarm
            # rings on its own clock: restart_flag, WRF_ALARM_SECS_TIL_NEXT_RING_51)
            sections["restart"] = {
                "interval": int(restart_s)
            }

        # 14. Nested Domains [domains] and [d02]..[d0N]
        # moving nests: prescribed moves (WRF built with "preset moves", -DMOVE_NESTS) are translated below; vortex
        # following (a wrf.exe built with -DVORTEX_CENTER: --vortex-following) by translate_vortex. time_to_move is
        # verified for vortex following only. The move_* lists and corral_dist matter only with num_moves > 0
        # (time_for_move2).
        if self.vortex_following:
            self._moves_domains = {"vortex_following": True}
            self.translate_vortex(sections, max_dom)
            if max_dom < 2:
                self._moves_domains = {}
        else:
            num_moves = self.get_opt("domains", "num_moves", 0)
            if num_moves is None:
                num_moves = 0
            if not isinstance(num_moves, int) or isinstance(num_moves, bool) or num_moves < 0 or num_moves > 50:
                self.error(f"WRF num_moves = {num_moves} is invalid (0 .. max_moves = 50).")
                num_moves = 0
            if num_moves > 0 and max_dom > 1:
                self.translate_moves(sections, num_moves, max_dom)
            else:
                for mv_key in ("move_id", "move_interval", "move_cd_x", "move_cd_y", "corral_dist"):
                    self.get_opt_list("domains", mv_key)  # no move: WRF does not read them
            for mv_key in ("vortex_interval", "max_vortex_speed", "track_level", "time_to_move"):
                if self.has_opt("domains", mv_key):
                    reg = REGISTRY_DEFAULTS.get(mv_key)
                    reg_def = reg[1] if reg else 0
                    n_mv = max(1, self._max_dom) if reg and reg[2] == "max_domains" else (
                        1 if reg and reg[2] == "1" else None)
                    vals = self.get_opt_list("domains", mv_key)
                    checked = vals[:n_mv] if n_mv is not None else vals
                    if any(v is not None and not _same_value(v, reg_def) for v in checked):
                        self.error(f"WRF moving nest option &domains.{mv_key} = {vals} is not supported by CPPWRF "
                                   "without --vortex-following (a wrf.exe built with vortex following, configure "
                                   "nesting 3; with prescribed moves time_to_move is not verified; prescribed moves "
                                   "are: num_moves, move_id, move_interval, move_cd_x, move_cd_y, corral_dist).")

        for vr_key in ("vert_refine_method", "vert_refine_fact"):
            if self.has_opt("domains", vr_key):
                vals = self.get_opt_list("domains", vr_key)
                if any((v != 1 if vr_key == "vert_refine_fact" else v != 0) for v in vals):
                    self.error(f"WRF vertical nest refinement (&domains.{vr_key} = {vals}) is not supported by CPPWRF.")

        if max_dom > 1:
            if case_name != "real":
                self.error(f"Nested domains (max_dom = {max_dom}) are only supported for real-data cases (got '{case_name}').")

            if 4 in self.get_opt_list("physics", "sf_surface_physics")[:max_dom]:
                # stock wrf.exe 4.8.0 -r8 aborts at the nest's start (interp_mask_field on the INTEGER cropcat, pgsxy,
                # IRNUM*); CPPWRF FP64 matches WRF with the Registry fix (interp_fcni / copy_fcni), docs/STATUS.md
                # real*4 passes those integers through REAL arguments (4 bytes): with opt_crop = opt_irr = 0 it equals
                # the fixed build, and CPPWRF FP32 matches it (NMPN3 FP32); crops / irrigation interpolate their bits
                # as REAL in real*4 (the FP32 build refuses them on nests)
                self.warn("WRF sf_surface_physics = 4 (Noah-MP) with nests: stock WRF 4.8.0 -r8 aborts at the nest's "
                          "start (Registry bug of the Noah-MP integer fields' nest interpolation); CPPWRF FP64 matches WRF "
                          "with that fix, CPPWRF FP32 matches stock WRF real*4 (with opt_crop / opt_irr != 0 the FP32 "
                          "build refuses Noah-MP nests: no real*4 reference).")
            if 3 in self.get_opt_list("physics", "sf_surface_physics")[:max_dom]:
                # the RUC fields fed back (Registry), RUCLSMINIT on the parent after the feedback (suite case RUCN3)
                self.warn("WRF sf_surface_physics = 3 (RUC) with nests: CPPWRF matches WRF in FP64 only (the FP32 "
                          "build refuses it: no real*4 reference).")
                # proven with 9 soil levels and the revised MM5 surface layer (RUCN3) only
                if (self.get_opt("physics", "num_soil_layers", 6) != 9
                        or self.get_dom_opt("physics", "sf_sfclay_physics", 0, 0) != 1
                        or self.get_dom_opt("physics", "bl_pbl_physics", 0, 0) == 2):
                    self.error("WRF sf_surface_physics = 3 (RUC) with nests is supported with num_soil_layers = 9 and "
                               "sf_sfclay_physics = 1 only (MYJSFC / the MYJ PBL and 6 soil levels are not proven on "
                               "nests).")

            feedback = self.get_dom_opt("domains", "feedback", 0, 1)
            if feedback not in (0, 1):
                self.error(f"WRF feedback = {feedback} is not supported; CPPWRF supports 0 (one-way) and 1 (two-way).")

            smooth_option = self.get_dom_opt("domains", "smooth_option", 0, 2)  # Registry default 2
            if smooth_option not in (0, 1, 2):
                self.error(f"WRF smooth_option = {smooth_option} is not supported; CPPWRF supports 0, 1, and 2.")

            sections["domains"] = {
                "max_dom": max_dom,
                "feedback": feedback,
                "smooth_option": smooth_option,
            }
            sections["domains"].update(getattr(self, "_moves_domains", {}))

            if self.has_opt("domains", "save_topo_from_real"):  # a wrfinput variable, not a namelist option
                self.error("save_topo_from_real is not a WRF namelist option (WRF reads it from wrfinput_d0N).")

            if self.has_opt("domains", "blend_width"):
                blend_w = self.get_dom_opt("domains", "blend_width", 0, 5)
                if not isinstance(blend_w, int) or blend_w < 0:
                    self.error(f"WRF blend_width = {blend_w} must be an integer >= 0.")
                elif blend_w != 5:
                    sections["domains"]["blend_width"] = blend_w

            if self.has_opt("bdy_control", "spec_bdy_width"):
                spec_bdy = self.get_dom_opt("bdy_control", "spec_bdy_width", 0, 5)
                if not isinstance(spec_bdy, int) or spec_bdy < 1:
                    self.error(f"WRF spec_bdy_width = {spec_bdy} must be an integer >= 1.")
                elif spec_bdy != 5:
                    sections["domains"]["spec_bdy_width"] = spec_bdy

            if self.has_opt("bdy_control", "nested"):
                self.get_opt_list("bdy_control", "nested")

            dom_dt: List[float] = [dt_val] * max_dom
            dom_out_iv: List[int] = [out_interval] * max_dom
            dom_diag_iv: List[int] = [diag_interval] * max_dom

            for d in range(max_dom):
                dom_id = d + 1
                tag = f"d{dom_id:02d}"
                # a missing entry is the Registry default .false. (the nest interpolated from its parent)
                if d > 0 and not self.get_dom_opt("time_control", "input_from_file", d, False, fallback_d0=False):
                    self.error(f"Domain {tag}: input_from_file = .false. (also the default of a missing entry) is "
                               f"not supported; CPPWRF requires wrfinput_{tag}.")

                if d == 0:
                    continue

                parent_id = self.get_dom_opt("domains", "parent_id", d, 0, fallback_d0=False)
                if not isinstance(parent_id, int) or parent_id < 1 or parent_id >= dom_id:
                    self.error(f"Domain {tag}: invalid parent_id = {parent_id} (must satisfy 1 <= parent_id < {dom_id}).")
                    p_idx = 0
                else:
                    p_idx = parent_id - 1

                i_start = self.get_dom_opt("domains", "i_parent_start", d, None, fallback_d0=False)
                j_start = self.get_dom_opt("domains", "j_parent_start", d, None, fallback_d0=False)
                grid_ratio = self.get_dom_opt("domains", "parent_grid_ratio", d, None, fallback_d0=False)
                ts_ratio = self.get_dom_opt("domains", "parent_time_step_ratio", d, 1, fallback_d0=False)  # Registry default 1

                # SINT's stencil reaches 2 parent cells beyond the nest; nearer the parent's edge WRF reads its
                # intermediate grid there (not verified): nests start at parent cell 3 and end 2 cells inside
                if i_start is None or not isinstance(i_start, int) or i_start < 3:
                    self.error(f"Domain {tag}: i_parent_start = {i_start} is not supported (must be an integer >= 3).")
                    if not isinstance(i_start, int) or i_start < 1:
                        i_start = 2
                if j_start is None or not isinstance(j_start, int) or j_start < 3:
                    self.error(f"Domain {tag}: j_parent_start = {j_start} is not supported (must be an integer >= 3).")
                    if not isinstance(j_start, int) or j_start < 1:
                        j_start = 2
                if grid_ratio is None or not isinstance(grid_ratio, int) or grid_ratio < 2:
                    self.error(f"Domain {tag}: parent_grid_ratio = {grid_ratio} is invalid (must be an integer >= 2).")
                    if not isinstance(grid_ratio, int) or grid_ratio < 1:
                        grid_ratio = 3
                if ts_ratio is None or not isinstance(ts_ratio, int) or ts_ratio < 1:
                    self.error(f"Domain {tag}: parent_time_step_ratio = {ts_ratio} is invalid (must be an integer >= 1).")
                    if not isinstance(ts_ratio, int) or ts_ratio < 1:
                        ts_ratio = grid_ratio

                # Validate child geometry against parent domain when dimensions are provided in &domains
                if self.has_opt("domains", "e_we"):
                    c_e_we = self.get_dom_opt("domains", "e_we", d, None, fallback_d0=False)
                    p_e_we = self.get_dom_opt("domains", "e_we", p_idx, None, fallback_d0=False)
                    c_s_we = self.get_dom_opt("domains", "s_we", d, 1, fallback_d0=False)
                    p_s_we = self.get_dom_opt("domains", "s_we", p_idx, 1, fallback_d0=False)
                    if c_e_we is not None and p_e_we is not None:
                        c_nx = c_e_we - c_s_we
                        p_nx = p_e_we - p_s_we
                        if c_nx <= 0:
                            self.error(f"Domain {tag}: invalid e_we = {c_e_we} (must be > {c_s_we}).")
                        elif c_nx % grid_ratio != 0:
                            self.error(f"Domain {tag}: (e_we - s_we) = {c_nx} is not divisible by parent_grid_ratio = {grid_ratio}.")
                        elif i_start + c_nx // grid_ratio - 1 > p_nx - 2:
                            self.error(f"Domain {tag}: nest X extent (i_parent_start={i_start}, nx={c_nx}, ratio={grid_ratio}) "
                                       f"reaches within 2 cells of parent domain d{parent_id:02d}'s edge (nx={p_nx}).")

                if self.has_opt("domains", "e_sn"):
                    c_e_sn = self.get_dom_opt("domains", "e_sn", d, None, fallback_d0=False)
                    p_e_sn = self.get_dom_opt("domains", "e_sn", p_idx, None, fallback_d0=False)
                    c_s_sn = self.get_dom_opt("domains", "s_sn", d, 1, fallback_d0=False)
                    p_s_sn = self.get_dom_opt("domains", "s_sn", p_idx, 1, fallback_d0=False)
                    if c_e_sn is not None and p_e_sn is not None:
                        c_ny = c_e_sn - c_s_sn
                        p_ny = p_e_sn - p_s_sn
                        if c_ny <= 0:
                            self.error(f"Domain {tag}: invalid e_sn = {c_e_sn} (must be > {c_s_sn}).")
                        elif c_ny % grid_ratio != 0:
                            self.error(f"Domain {tag}: (e_sn - s_sn) = {c_ny} is not divisible by parent_grid_ratio = {grid_ratio}.")
                        elif j_start + c_ny // grid_ratio - 1 > p_ny - 2:
                            self.error(f"Domain {tag}: nest Y extent (j_parent_start={j_start}, ny={c_ny}, ratio={grid_ratio}) "
                                       f"reaches within 2 cells of parent domain d{parent_id:02d}'s edge (ny={p_ny}).")

                if self.has_opt("domains", "e_vert"):
                    # a domain without an entry has the Registry default 31 (check_a_mundo compares those too)
                    c_ev = self.get_dom_opt("domains", "e_vert", d, REGISTRY_DEFAULTS["e_vert"][1], fallback_d0=False)
                    p_ev = self.get_dom_opt("domains", "e_vert", p_idx, REGISTRY_DEFAULTS["e_vert"][1],
                                            fallback_d0=False)
                    if c_ev is not None and p_ev is not None and c_ev != p_ev:
                        self.error(f"Domain {tag}: e_vert = {c_ev} must match parent domain e_vert = {p_ev}.")

                # a nest's dx / dy entries are not used: check_a_mundo sets dx(1) / dy(1) over the accumulated
                # parent_grid_ratio (the model passes that to the nest's wrfinput check, src/cases/nest_driver.cpp)

                # Validate child physics options and ensure consistency with root [phys]
                phys_over = {}
                for pk in ("mp_physics", "sf_sfclay_physics", "sf_surface_physics", "bl_pbl_physics",
                           "cu_physics", "ra_lw_physics", "ra_sw_physics", "radt", "bldt", "cudt",
                           "prec_acc_dt", "ishallow", "clos_choice", "kfeta_trigger", "sf_urban_physics", "cu_rad_feedback",
                           "bmj_rad_feedback"):
                    if self.has_opt("physics", pk):
                        v_d = self.get_dom_opt("physics", pk, d, None)
                        v_0 = self.get_dom_opt("physics", pk, 0, None)
                        if pk == "sf_urban_physics":  # check_a_mundo: every domain runs the innermost domain's
                            pass
                        elif pk in SUPPORTED_OPTIONS and v_d is not None and v_d not in SUPPORTED_OPTIONS[pk]:
                            self.error(f"Domain {tag}: WRF {pk} = {v_d} is not supported by CPPWRF.")
                        elif pk == "cu_physics" and v_d != v_0 and v_d != 0:
                            self.error(f"Domain {tag}: WRF cu_physics = {v_d} differs from domain 1's {v_0}: wrf.exe "
                                       "stops (\"cu_physics must be equal for all domains (or = zero)\", check_a_mundo).")
                        elif v_d != v_0 and pk in PER_DOMAIN_PHYS:
                            phys_over[pk] = v_d  # [d0N] phys_<key>
                        elif v_d != v_0:
                            self.error(f"Domain {tag}: per-domain physics override &physics.{pk} = {v_d} "
                                       f"(domain 1 has {v_0}) is not supported; only "
                                       f"{', '.join(sorted(PER_DOMAIN_PHYS))} may differ between domains.")
                # a domain runs CPPWRF's column physics with a surface layer, LSM, PBL or cumulus scheme (one of the
                # first three: every domain); cu_physics on one of parent and nest only, without the others: WRF
                # feeds the nest's state arrays (RAINC, TSK, XLAND, ...) back, which a nest without column physics
                # does not carry in CPPWRF
                if not any(self.get_dom_opt("physics", k, 0, 0) for k in ("sf_sfclay_physics", "sf_surface_physics",
                                                                         "bl_pbl_physics")):
                    cu_d = self.get_dom_opt("physics", "cu_physics", d, 0) or 0
                    cu_p = self.get_dom_opt("physics", "cu_physics", p_idx, 0) or 0
                    if (cu_d != 0) != (cu_p != 0):
                        self.error(f"Domain {tag}: cu_physics = {cu_d} under a parent with cu_physics = {cu_p} and no "
                                   "surface layer, LSM or PBL scheme is not supported (the nest feedback of the "
                                   "state arrays of a domain without column physics is not ported).")

                if dom_id == 2:
                    sections["domains"]["i_parent_start"] = i_start
                    sections["domains"]["j_parent_start"] = j_start
                    sections["domains"]["parent_grid_ratio"] = grid_ratio
                    sections["domains"]["parent_time_step_ratio"] = ts_ratio

                sections.setdefault(tag, {})
                if dom_id >= 3 or parent_id != dom_id - 1:
                    sections[tag]["parent_id"] = parent_id
                    sections[tag]["i_parent_start"] = i_start
                    sections[tag]["j_parent_start"] = j_start
                    sections[tag]["parent_grid_ratio"] = grid_ratio
                    sections[tag]["parent_time_step_ratio"] = ts_ratio

                sections[tag]["wrfinput"] = f"wrfinput_{tag}"
                for k in ("e_we", "e_sn", "e_vert"):  # checked against wrfinput_d0N as input_wrf.F does
                    sections[tag][k] = self.get_dom_opt("domains", k, d, REGISTRY_DEFAULTS[k][1],
                                                        fallback_d0=False)  # the nest driver's real.<k>
                for pk, v in phys_over.items():
                    sections[tag]["phys_" + pk] = v
                child_dt = dom_dt[p_idx] / float(ts_ratio)  # the model derives it the same way (no [d0N] dt)
                dom_dt[d] = child_dt

                child_out_iv = self.history_steps(d, child_dt, dom_out_iv[p_idx] * ts_ratio)
                child_diag_iv = 1 if child_out_iv == 1 else min(child_out_iv, dom_diag_iv[p_idx] * ts_ratio)
                dom_out_iv[d] = child_out_iv
                dom_diag_iv[d] = child_diag_iv
                sections[tag]["out_interval"] = child_out_iv
                sections[tag]["diag_interval"] = child_diag_iv
                if self.get_opt("time_control", "output_diagnostics", 0) == 1 and has_physics_suite:
                    iv3 = self.auxhist3_minutes(d, child_dt)
                    if iv3 != sections["phys"].get("auxhist3_interval"):
                        sections[tag]["phys_auxhist3_interval"] = iv3
                if sections.get("phys", {}).get("nwp_diagnostics") == 1:
                    hi = self.get_dom_opt("time_control", "history_interval", d, 0) or 0
                    if hi <= 0:
                        self.error(f"Domain {tag}: WRF nwp_diagnostics = 1 with history_interval = 0: "
                                   "diagnostic_output_nwp divides by history_interval*60/dt, wrf.exe stops.")
                    elif hi != sections.get("phys", {}).get("nwp_history_interval"):
                        sections[tag]["phys_nwp_history_interval"] = hi

                if self.has_opt("dynamics", "non_hydrostatic"):
                    if not self.get_dom_opt("dynamics", "non_hydrostatic", d, True):
                        self.error(f"Domain {tag}: non_hydrostatic = .false. is unsupported; CPPWRF is strictly non-hydrostatic.")

                dyn_dom_map = (
                    ("diff_opt", "diff_opt"),
                    ("km_opt", "km_opt"),
                    ("diff_6th_opt", "diff_6th_opt"),
                    ("diff_6th_factor", "diff_6th_factor"),
                    ("zdamp", "zdamp"),
                    ("dampcoef", "dampcoef"),
                    ("khdif", "khdif"),
                    ("kvdif", "kvdif"),
                    ("moist_adv_opt", "moist_adv_opt"),
                    ("scalar_adv_opt", "scalar_adv_opt"),
                    ("tke_adv_opt", "tke_adv_opt"),
                    ("h_mom_adv_order", "h_adv_order"),
                    ("v_mom_adv_order", "v_adv_order"),
                    ("c_s", "c_s"),
                    ("c_k", "c_k"),
                    ("gwd_opt", "gwd_opt"),
                    ("epssm", "epssm"),
                    ("smdiv", "smdiv"),
                    ("emdiv", "emdiv"),
                    ("mix_isotropic", "mix_isotropic"),
                    ("mix_upper_bound", "mix_upper_bound"),
                    ("mix_full_fields", "mix_full_fields"),
                    ("tke_drag_coefficient", "tke_drag_coefficient"),
                    ("tke_heat_flux", "tke_heat_flux"),
                    ("tke_upper_bound", "tke_upper_bound"),
                    ("moist_mix2_off", "moist_mix2_off"),
                    ("scalar_mix2_off", "scalar_mix2_off"),
                    ("tke_mix2_off", "tke_mix2_off"),
                    ("moist_mix6_off", "moist_mix6_off"),
                    ("scalar_mix6_off", "scalar_mix6_off"),
                    ("tke_mix6_off", "tke_mix6_off"),
                )
                for nml_k, ini_k in dyn_dom_map:
                    if self.has_opt("dynamics", nml_k):
                        v_d = self.get_dom_opt("dynamics", nml_k, d, None)
                        v_0 = self.get_dom_opt("dynamics", nml_k, 0, None)
                        if ini_k in SUPPORTED_OPTIONS and v_d is not None and v_d not in SUPPORTED_OPTIONS[ini_k] and not (
                                ini_k == "km_opt" and v_d == 0 and self.get_dom_opt("dynamics", "diff_opt", d, 0) == 0):
                            self.error(f"Domain {tag}: WRF {nml_k} = {v_d} is not supported.")
                        elif ini_k in ("moist_adv_opt", "scalar_adv_opt", "tke_adv_opt") and v_d not in ADV_OPTS:
                            self.error(f"Domain {tag}: WRF {nml_k} = {v_d} is not supported; {ADV_OPTS_TEXT}")
                        elif ini_k == "mix_isotropic" and v_d not in (0, 1):
                            self.error(f"Domain {tag}: WRF {nml_k} = {v_d} is not supported (0 or 1 only).")
                        elif ini_k == "diff_6th_opt" and v_d not in (0, 1, 2):
                            self.error(f"Domain {tag}: WRF diff_6th_opt = {v_d} is not supported (0, 1, or 2 only).")
                        elif ini_k in ("diff_6th_factor", "mix_upper_bound", "tke_upper_bound") and float(v_d) <= 0.0:
                            self.error(f"Domain {tag}: WRF {nml_k} = {v_d} must be > 0.")
                        # a nest inherits [dyn]: domain 1 writes diff_6th_factor only with its own diff_6th_opt /= 0
                        inherited = v_0 if ini_k != "diff_6th_factor" or ini_k in sections["dyn"] else 0.12
                        if v_d != inherited and v_d is not None:
                            sections[tag][ini_k] = int(v_d) if isinstance(v_d, (int, float)) and float(v_d).is_integer() and ini_k in ("khdif", "kvdif", "zdamp") else v_d
                            if ini_k in ("khdif", "kvdif") and self.get_dom_opt("dynamics", "diff_opt", d, 0) == 0:
                                sections[tag]["diff_opt"] = 0  # WRF: no diffusion; CPPWRF's default with khdif/kvdif is 1
                # the other &dynamics max_domains options the translator reads have one value in CPPWRF; WRF runs each
                # domain with its own entry (a missing entry is the Registry default, pad_max_domains)
                for nml_k in ("h_sca_adv_order", "v_sca_adv_order", "top_lid", "momentum_adv_opt",
                              "phi_adv_z", *UNSUPPORTED_DYNAMICS_SWITCHES):
                    if self.has_opt("dynamics", nml_k):
                        v_d = self.get_dom_opt("dynamics", nml_k, d, None)
                        v_0 = self.get_dom_opt("dynamics", nml_k, 0, None)
                        if v_d != v_0:
                            self.error(f"Domain {tag}: WRF {nml_k} = {v_d} differs from domain 1's {v_0}; "
                                       "CPPWRF uses domain 1's value on every domain.")
                # WRF advects the scalars of each domain with its own h_sca / v_sca_adv_order (Registry 5 / 3 whatever
                # the momentum orders); CPPWRF's [d0N] h_adv_order / v_adv_order serve momentum and scalars
                for sca_k, mom_k, def_sca, def_mom in (("h_sca_adv_order", "h_mom_adv_order", 5, 5),
                                                       ("v_sca_adv_order", "v_mom_adv_order", 3, 3)):
                    sca_d = self.get_dom_opt("dynamics", sca_k, d, def_sca)
                    mom_d = self.get_dom_opt("dynamics", mom_k, d, def_mom)
                    if sca_d != mom_d:
                        self.error(f"Domain {tag}: WRF {sca_k} = {sca_d} differs from {mom_k} = {mom_d}; CPPWRF uses "
                                   "a single advection order for momentum and scalars.")

                if self.has_opt("dynamics", "time_step_sound"):
                    tss_d = self.get_dom_opt("dynamics", "time_step_sound", d, 0)
                    tss_0 = self.get_dom_opt("dynamics", "time_step_sound", 0, 0)
                    if tss_d != tss_0:
                        sections[tag]["time_step_sound"] = tss_d

        self.translate_fdda(sections, max_dom, has_physics_suite, case_name)
        self.translate_obs(sections, max_dom, has_physics_suite, case_name)
        self.check_input_intervals(sections, max_dom)

        # s_we / s_sn / s_vert set WRF's domain start index (ids = s_we, frame/module_domain.F); a real case reads
        # its dimensions from wrfinput (start index 1)
        if case_name == "real":
            for k in ("s_we", "s_sn", "s_vert"):
                if any(v not in (1, None) for v in self.get_opt_list("domains", k)[:max(1, self._max_dom)]):
                    self.error(f"WRF {k} other than 1 is not supported for real-data runs.")

        # check_a_mundo (wrf_tsin_exist): a file named tslist in wrf.exe's directory (the namelist's; else the real
        # data's) turns the time series on (process_time_series = 1): [output] tslist and &domains max_ts_locs,
        # ts_buf_size, max_ts_level, tslist_unstagger_winds
        ts_dirs = [d for d in (os.path.dirname(self.namelist_path) if self.namelist_path else None, self.real_dir) if d]
        ts_file = next((os.path.join(d, "tslist") for d in ts_dirs if os.path.isfile(os.path.join(d, "tslist"))), None)
        if ts_file:
            if case_name != "real":
                self.error(f"A tslist file in {os.path.dirname(ts_file)}: time series of ideal cases are not supported "
                           "by CPPWRF.")
            else:
                sections["output"]["tslist"] = os.path.abspath(ts_file)
                self.warn("A tslist file (time series): CPPWRF matches WRF in FP64 only (the FP32 build refuses it: "
                          "no real*4 reference).")
                for key, default in (("max_ts_locs", 5), ("ts_buf_size", 200), ("max_ts_level", 15)):
                    v = self.get_opt("domains", key, default)
                    if v != default:
                        sections["output"][key] = v
                if self.get_opt("domains", "tslist_unstagger_winds", False):
                    sections["output"]["tslist_unstagger_winds"] = True

        # 15. Check for unused / ignored options
        wrf_groups = {g for g, _ in WRF_NAMELIST_OPTIONS}  # a group WRF does not read is not checked (WRF skips it)
        for grp_name, grp_dict in self.nml.items():
            for key_name, vals in grp_dict.items():
                if grp_name in wrf_groups and (grp_name, key_name) not in WRF_NAMELIST_OPTIONS:
                    # module_io: a namelist read error ("ERROR reading namelist ...") is fatal in wrf.exe
                    self.error(f"&{grp_name}.{key_name} is not a WRF 4.8.0 namelist option (wrf.exe stops reading "
                               f"the namelist).")
                elif (grp_name, key_name) not in self.used_keys:
                    reg = REGISTRY_DEFAULTS.get(key_name)
                    n = max(1, self._max_dom) if reg and reg[2] == "max_domains" else (
                        1 if reg and reg[2] == "1" else len(vals))
                    if key_name in IGNORED_WRF_OPTIONS:
                        self.notice(f"Option &{grp_name}.{key_name} = {vals[0] if vals else None}: {IGNORED_WRF_OPTIONS[key_name]}")
                    elif grp_name not in wrf_groups:
                        self.warn(f"Option &{grp_name}.{key_name} = {vals}: wrf.exe does not read &{grp_name}.")
                    elif reg and all(_same_value(v, reg[1]) for v in vals[:n]):
                        self.notice(f"Option &{grp_name}.{key_name} = {vals[:n]}: WRF's default.")
                    elif key_name in NO_EFFECT_OPTIONS or grp_name in NO_EFFECT_OPTIONS:
                        reason = NO_EFFECT_OPTIONS.get(key_name) or NO_EFFECT_OPTIONS[grp_name]
                        self.notice(f"Option &{grp_name}.{key_name} = {vals[:n]}: {reason}")
                    else:  # a WRF option that changes wrf.exe's run or output and has no port
                        self.error(f"WRF &{grp_name}.{key_name} = {vals[:n]} is not supported by CPPWRF (WRF's default "
                                   f"{reg[1] if reg else '?'}; CPPWRF has no port of it).")

        if getattr(self, "_moving_ids", None):
            self.check_moving_nest_physics(sections)
        return sections

    def check_moving_nest_physics(self, sections: Dict[str, Dict[str, Any]]) -> None:
        """The physics start_domain's phy_init runs on a moved nest's new points (dyn_em/start_em.F:1007-1101 with
        grid%moved): CPPWRF ports it (src/cases/real_physics.cpp phy_init_moved / check_phy_init_moved) with the column
        physics suite for mp_physics 0 / 6, cu_physics 0 / 1, bl_pbl_physics 0 / 1, sf_sfclay_physics 0 / 1,
        sf_surface_physics 0 / 2, ra_lw / ra_sw_physics 0 / 4, without urban, fractional_seaice, sst_update,
        tmn_update, usemonalb, gwd_opt, the terrain options and grid_fdda (fg_init's fddagdinit). The model checks
        the same before the first step."""
        phys = sections.get("phys", {})
        allowed = {"mp_physics": (0, 6), "cu_physics": (0, 1), "bl_pbl_physics": (0, 1), "sf_sfclay_physics": (0, 1),
                   "sf_surface_physics": (0, 2), "ra_lw_physics": (0, 4), "ra_sw_physics": (0, 4)}
        off = ("sf_urban_physics", "fractional_seaice", "sst_update", "tmn_update", "usemonalb", "topo_wind",
               "slope_rad", "topo_shading")
        for mid in sorted(self._moving_ids):
            tag = f"d{mid:02d}"
            dsec = sections.get(tag, {})

            def eff(sec: str, key: str) -> Any:
                if f"{sec}_{key}" in dsec:
                    return dsec[f"{sec}_{key}"]
                return sections.get(sec, {}).get(key, 0)

            vals = {k: eff("phys", k) for k in allowed}
            if not any(vals[k] for k in ("sf_sfclay_physics", "sf_surface_physics", "bl_pbl_physics", "cu_physics")):
                self.error(f"WRF moving nest {tag} without surface-layer, land-surface, PBL or cumulus physics is not "
                           "supported by CPPWRF (phy_init of a moved nest is ported with the column physics only).")
            bad = [f"{k} = {v}" for k, v in vals.items() if v not in allowed[k]]
            bad += [f"{k} = {eff('phys', k)}" for k in off if eff("phys", k) not in (0, False, None)]
            if eff("dyn", "gwd_opt") not in (0, None):
                bad.append(f"gwd_opt = {eff('dyn', 'gwd_opt')}")
            if eff("fdda", "grid_fdda") not in (0, None):
                bad.append(f"grid_fdda = {eff('fdda', 'grid_fdda')}")
            if bad:
                self.error(f"WRF moving nest {tag} with {', '.join(bad)} is not supported by CPPWRF: phy_init of a "
                           "moved nest is ported for mp_physics 0 / 6, cu_physics 0 / 1, bl_pbl_physics 0 / 1, "
                           "sf_sfclay_physics 0 / 1, sf_surface_physics 0 / 2, ra_lw / ra_sw_physics 0 / 4 without "
                           "urban, fractional_seaice, sst_update, tmn_update, usemonalb, gwd_opt, the terrain options "
                           "and grid_fdda.")

    def format_ini(self, sections: Dict[str, Dict[str, Any]]) -> str:
        """Format translated sections into standard CPPWRF INI string."""
        lines = []
        lines.append("# Translated from WRF namelist.input by tools/wrf2cppwrf.py")
        if self.namelist_path:
            lines.append(f"# Source: {self.namelist_path}")
        lines.append(f"# Generated: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")

        if self.warnings:
            lines.append("#")
            lines.append("# Translation Warnings:")
            for w in self.warnings:
                lines.append(f"#   - [WARN] {w}")

        if self.notices:
            lines.append("#")
            lines.append("# Translation Notices (unmapped/ignored WRF infrastructure):")
            for n in self.notices:
                lines.append(f"#   - [INFO] {n}")

        lines.append("")

        section_order = ["run", "real", "domain", "case", "time", "dyn", "moist", "phys", "restart", "output", "tracers", "domains"]
        remaining = [s for s in sections if s not in section_order]

        for sec in section_order + remaining:
            if sec not in sections or not sections[sec]:
                continue
            lines.append(f"[{sec}]")
            for k, v in sections[sec].items():
                text = _format_num(v)
                # the INI reader cuts a value at a comment character and ends it at a line break (${...} is kept: the
                # translation writes ${CPPWRF_WRF_RUNS} itself; cppwrf-wrf refuses a run directory holding it)
                bad = [c for c in ("#", ";", "\n", "\r") if c in text]
                if bad:
                    self.error(f"{sec}.{k} = {text!r}: {' and '.join(map(repr, bad))} cannot appear in a CPPWRF "
                               "configuration value")
                lines.append(f"{k} = {text}")
            lines.append("")

        return "\n".join(lines).rstrip() + "\n"


# -----------------------------------------------------------------------------
# CLI Entry Point
# -----------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Translate WRF namelist.input to CPPWRF .ini configuration",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python3 tools/wrf2cppwrf.py ~/wrf_real/run_R0_r8/namelist.input -o run_r0.ini
  python3 tools/wrf2cppwrf.py ~/wrf_ref/run_hill_p0/namelist.input -o hill.ini
  python3 tools/wrf2cppwrf.py ~/wrf_real/run_P1/namelist.input --format wrfout
"""
    )
    parser.add_argument("namelist", help="Path to WRF namelist.input")
    parser.add_argument("-o", "--output", help="Output .ini file path (default: stdout)")
    parser.add_argument("--case", help="Explicitly specify CPPWRF case (e.g. real, em_hill2d_x, em_quarter_ss, straka)")
    parser.add_argument("--real-dir", help="Path to directory containing wrfinput_d01 / wrfbdy_d01 (for real case)")
    parser.add_argument("--table-dir", help="Path to physics tables directory (for Noah LSM / radiation)")
    parser.add_argument("--format", choices=["native", "wrfout", "both"], default="native",
                        help="Output format (native binary, WRF NetCDF wrfout, or both)")
    parser.add_argument("--explicit-files", action="store_true",
                        help="Explicitly write wrfinput = wrfinput_d01 and wrfbdy = wrfbdy_d01 in [real]")
    parser.add_argument("--vortex-following", action="store_true",
                        help="The namelist is for a wrf.exe built with vortex following (configure nesting option 3, "
                             "-DMOVE_NESTS -DVORTEX_CENTER): the nest follows the vortex (vortex_interval, "
                             "max_vortex_speed, track_level, time_to_move, corral_dist); the prescribed moves are "
                             "ignored, as in such a build")
    parser.add_argument("--strict", action="store_true",
                        help="Treat warnings as errors and exit with non-zero code")

    args = parser.parse_args()

    if not os.path.exists(args.namelist):
        sys.stderr.write(f"Error: namelist file not found: {args.namelist}\n")
        sys.exit(2)

    try:
        with open(args.namelist, "r", encoding="utf-8", errors="replace") as f:
            text = f.read()
    except Exception as e:
        sys.stderr.write(f"Error reading namelist: {e}\n")
        sys.exit(2)

    try:
        nml = parse_namelist(text)
    except Exception as e:
        sys.stderr.write(f"Error parsing Fortran namelist: {e}\n")
        sys.exit(2)

    translator = WrfTranslator(
        nml,
        namelist_path=args.namelist,
        override_case=args.case,
        real_dir=args.real_dir,
        table_dir=args.table_dir,
        output_format=args.format,
        explicit_files=args.explicit_files,
        vortex_following=args.vortex_following
    )

    sections = translator.translate()
    ini_content = translator.format_ini(sections)

    for notice in translator.notices:
        sys.stderr.write(f"[INFO] {notice}\n")
    for warn in translator.warnings:
        sys.stderr.write(f"[WARNING] {warn}\n")
    for err in translator.errors:
        sys.stderr.write(f"[ERROR] {err}\n")

    if args.output:
        os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
        with open(args.output, "w", encoding="utf-8") as f:
            f.write(ini_content)
    else:
        sys.stdout.write(ini_content)

    if translator.errors:
        sys.exit(1)
    if args.strict and translator.warnings:
        sys.exit(1)

    sys.exit(0)


if __name__ == "__main__":
    main()
