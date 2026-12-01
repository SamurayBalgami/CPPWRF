# Security policy

## Supported versions

Security fixes go into the latest release and the `main` branch.

| Version | Supported |
|---|---|
| 1.6.2 (latest release) | yes |
| Earlier releases | no |

## Reporting a vulnerability

Use [GitHub private vulnerability reporting](https://github.com/Xassemblianist/CPPWRF/security/advisories/new) or email [omer@cppwrf.org](mailto:omer@cppwrf.org) to report a vulnerability privately.

Include the version (`cppwrf --version`), what an attacker can do, and the steps or files that show it. You will get
an answer within a week. When the problem is confirmed, a fix is released and the advisory credits you unless you
prefer otherwise.

## Scope

CPPWRF is a numerical model that runs as the user who starts it and reads files the user gives it. Relevant
problems include:

- memory errors (buffer overflows, out-of-bounds reads) triggered by a namelist, configuration file or NetCDF input
  file, including the met_em, wrfinput, wrfbdy and wrfrst files;
- the Python package or the tools (`cppwrf-run`, `cppwrf-wrf`, `cppwrf-realexe`, `cppwrf-check`, `cppwrf-compare`,
  `cppwrf-bench`, `cppwrf-fit`, `cppwrf-post`, `cppwrf-verify-obs`) executing code or writing outside the run directory because of their input;
- the release tarballs, containers or recipes in packaging/.

A wrong forecast or a difference from WRF is a bug, not a security problem: use the bug report template.
