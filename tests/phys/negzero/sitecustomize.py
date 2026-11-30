# SPDX-License-Identifier: GPL-3.0-or-later
"""Signed-zero inputs for the column tests: with PYTHONPATH=tests/phys/negzero and CPPWRF_NEGZERO=1, a script named
generate_inputs*.py writes every floating +0.0 of its arrays (ndarray.tofile / .tobytes) and of struct.pack as -0.0.
WRF's Fortran and the C++ port then read the same -0.0 inputs, so a MIN / MAX whose operands tie at zero (gfortran:
the constant wins, otherwise the second operand) shows a sign difference in the outputs. Other scripts (the
comparisons) are not touched."""
import os
import sys

_script = os.path.basename(sys.argv[0]) if sys.argv and sys.argv[0] else ""
if os.environ.get("CPPWRF_NEGZERO") == "1" and _script.startswith("generate_inputs") and _script.endswith(".py"):
    import re
    import struct
    import numpy as np

    class _NZA(np.ndarray):
        def _flip(self):
            a = np.asarray(self)
            if a.dtype.kind == "f":
                a = a.copy()
                a[(a == 0) & ~np.signbit(a)] = -0.0
            return a

        def tofile(self, *args, **kw):
            return self._flip().tofile(*args, **kw)

        def tobytes(self, *args, **kw):
            return self._flip().tobytes(*args, **kw)

    _pack = struct.pack

    def _negpack(fmt, *vals):
        return _pack(fmt, *[(-0.0 if (isinstance(v, float) and v == 0.0) else v) for v in vals])

    struct.pack = _negpack
    _path = os.path.abspath(sys.argv[0])
    _src = open(_path).read()
    _src = re.sub(r"\.(tofile|tobytes)\(", r".view(__negzero_nza__).\1(", _src)
    _g = {"__name__": "__main__", "__file__": _path, "__negzero_nza__": _NZA}
    sys.path.insert(0, os.path.dirname(_path))
    _code = 0
    try:
        exec(compile(_src, _path, "exec"), _g)
    except SystemExit as e:
        _code = e.code if isinstance(e.code, int) else (0 if e.code is None else 1)
    except BaseException:
        import traceback
        traceback.print_exc()
        _code = 1
    sys.stdout.flush()
    sys.stderr.flush()
    os._exit(_code)  # the script ran here, during site's import: do not run it again
