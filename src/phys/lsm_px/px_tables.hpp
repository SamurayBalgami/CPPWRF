// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// Generated from WRF v4.8.0 phys/module_sf_pxlsm_data.F by gen_px_tables.py: the Pleim-Xiu land-use tables
// (DATA statements, the literals as in WRF's text; REAL in WRF, real here).
#include "core/precision.hpp"

namespace cppwrf::phys::pxlsm {

inline constexpr real rsmin_modis[61] = {
    real(175.0), real(120.0), real(175.0), real(200.0), real(200.0), real(200.0), real(200.0), real(150.0),
    real(120.0), real(100.0), real(200.0), real(70.0), real(150.0), real(100.0), real(9999.0), real(100.0),
    real(9999.0), real(175.0), real(120.0), real(100.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(150.0), real(150.0), real(150.0), real(150.0), real(150.0), real(150.0),
    real(150.0), real(150.0), real(150.0), real(150.0), real(150.0),
};
inline constexpr real z00_modis[61] = {
    real(100.0), real(90.0), real(100.0), real(100.0), real(100.0), real(15.0), real(15.0), real(25.0),
    real(15.0), real(7.0), real(20.0), real(10.0), real(80.0), real(30.0), real(1.2), real(5.0),
    real(0.1), real(30.0), real(15.0), real(10.0), real(0.1), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(80.0), real(80.0), real(80.0), real(80.0), real(80.0), real(80.0),
    real(80.0), real(80.0), real(80.0), real(80.0), real(80.0),
};
inline constexpr real veg0_modis[61] = {
    real(93.0), real(92.0), real(60.0), real(91.0), real(92.0), real(40.0), real(20.0), real(70.0),
    real(70.0), real(50.0), real(65.0), real(90.0), real(5.0), real(80.0), real(0.1), real(0.5),
    real(0.0), real(70.0), real(40.0), real(20.0), real(0.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(5.0), real(5.0), real(5.0), real(5.0), real(5.0), real(5.0),
    real(5.0), real(5.0), real(5.0), real(5.0), real(5.0),
};
inline constexpr real vegmn0_modis[61] = {
    real(93.0), real(92.0), real(60.0), real(91.0), real(92.0), real(20.0), real(10.0), real(60.0),
    real(40.0), real(20.0), real(35.0), real(20.0), real(5.0), real(40.0), real(0.1), real(0.5),
    real(0.0), real(50.0), real(20.0), real(5.0), real(0.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(5.0), real(5.0), real(5.0), real(5.0), real(5.0), real(5.0),
    real(5.0), real(5.0), real(5.0), real(5.0), real(5.0),
};
inline constexpr real lai0_modis[61] = {
    real(5.5), real(6.0), real(3.0), real(6.0), real(5.5), real(1.5), real(1.5), real(2.3),
    real(1.5), real(1.5), real(2.5), real(3.5), real(2.0), real(3.5), real(0.1), real(0.2),
    real(0.0), real(3.4), real(2.4), real(1.4), real(0.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(2.0), real(2.0), real(2.0), real(2.0), real(2.0), real(2.0),
    real(2.0), real(2.0), real(2.0), real(2.0), real(2.0),
};
inline constexpr real laimn0_modis[61] = {
    real(3.5), real(3.5), real(1.5), real(2.0), real(2.5), real(1.0), real(1.3), real(2.0),
    real(1.5), real(1.5), real(2.0), real(1.5), real(1.5), real(1.5), real(0.1), real(0.1),
    real(0.0), real(2.0), real(1.0), real(0.1), real(0.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(1.5), real(1.5), real(1.5), real(1.5), real(1.5), real(1.5),
    real(1.5), real(1.5), real(1.5), real(1.5), real(1.5),
};
inline constexpr real snup0_modis[61] = {
    real(0.08), real(0.08), real(0.08), real(0.08), real(0.08), real(0.03), real(0.035), real(0.03),
    real(0.04), real(0.04), real(0.08), real(0.04), real(0.04), real(0.04), real(0.02), real(0.02),
    real(0.01), real(0.80), real(0.40), real(0.015), real(0.01), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(0.04), real(0.04), real(0.04), real(0.04), real(0.04), real(0.04),
    real(0.04), real(0.04), real(0.04), real(0.04), real(0.04),
};
inline constexpr real albf_modis[61] = {
    real(12.0), real(12.0), real(14.0), real(16.0), real(13.0), real(22.0), real(20.0), real(22.0),
    real(20.0), real(19.0), real(17.0), real(18.0), real(11.0), real(18.0), real(60.0), real(25.0),
    real(8.0), real(15.0), real(15.0), real(25.0), real(8.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(11.0), real(11.0), real(11.0), real(11.0), real(11.0), real(11.0),
    real(11.0), real(11.0), real(11.0), real(11.0), real(11.0),
};
inline constexpr real snoalb_modis[61] = {
    real(30.0), real(30.0), real(30.0), real(40.0), real(35.0), real(50.0), real(60.0), real(50.0),
    real(50.0), real(70.0), real(50.0), real(66.0), real(46.0), real(68.0), real(82.0), real(75.0),
    real(8.0), real(45.0), real(55.0), real(75.0), real(8.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0), real(9999.0),
    real(9999.0), real(9999.0), real(46.0), real(46.0), real(46.0), real(46.0), real(46.0), real(46.0),
    real(46.0), real(46.0), real(46.0), real(46.0), real(46.0),
};

inline constexpr real rsmin_nlcd50[50] = {
    real(9999.0), real(9999.0), real(120.0), real(120.0), real(140.0), real(160.0), real(100.0), real(100.0),
    real(200.0), real(175.0), real(200.0), real(200.0), real(200.0), real(100.0), real(100.0), real(100.0),
    real(100.0), real(100.0), real(80.0), real(70.0), real(200.0), real(200.0), real(164.0), real(200.0),
    real(164.0), real(120.0), real(120.0), real(120.0), real(100.0), real(100.0), real(9999.0), real(175.0),
    real(120.0), real(175.0), real(200.0), real(200.0), real(200.0), real(200.0), real(150.0), real(120.0),
    real(100.0), real(160.0), real(70.0), real(150.0), real(100.0), real(9999.0), real(100.0), real(9999.0),
    real(9999.0), real(9999.0),
};
inline constexpr real z00_nlcd50[50] = {
    real(0.10), real(1.20), real(30.0), real(40.0), real(60.0), real(100.0), real(5.0), real(5.0),
    real(100.0), real(100.0), real(100.0), real(10.0), real(15.0), real(7.0), real(7.0), real(5.0),
    real(5.0), real(5.0), real(7.0), real(10.0), real(55.0), real(80.0), real(30.0), real(60.0),
    real(30.0), real(11.0), real(11.0), real(11.0), real(5.0), real(5.0), real(0.1), real(100.0),
    real(90.0), real(100.0), real(100.0), real(100.0), real(15.0), real(15.0), real(25.0), real(15.0),
    real(7.0), real(20.0), real(10.0), real(80.0), real(30.0), real(1.2), real(5.0), real(0.1),
    real(0.1), real(0.1),
};
inline constexpr real veg0_nlcd50[50] = {
    real(00.0), real(5.0), real(90.0), real(70.0), real(40.0), real(15.0), real(20.0), real(15.0),
    real(95.0), real(90.0), real(95.0), real(50.0), real(75.0), real(85.0), real(80.0), real(80.0),
    real(80.0), real(50.0), real(95.0), real(95.0), real(90.0), real(90.0), real(90.0), real(90.0),
    real(90.0), real(85.0), real(85.0), real(85.0), real(60.0), real(60.0), real(0.0), real(90.0),
    real(95.0), real(95.0), real(95.0), real(95.0), real(90.0), real(75.0), real(80.0), real(70.0),
    real(85.0), real(75.0), real(95.0), real(40.0), real(95.0), real(5.0), real(20.0), real(0.0),
    real(0.0), real(0.0),
};
inline constexpr real vegmn0_nlcd50[50] = {
    real(00.0), real(2.0), real(80.0), real(60.0), real(30.0), real(05.0), real(05.0), real(5.0),
    real(50.0), real(80.0), real(60.0), real(20.0), real(50.0), real(60.0), real(20.0), real(20.0),
    real(20.0), real(20.0), real(80.0), real(10.0), real(80.0), real(80.0), real(80.0), real(80.0),
    real(80.0), real(40.0), real(40.0), real(40.0), real(20.0), real(20.0), real(0.0), real(80.0),
    real(85.0), real(50.0), real(50.0), real(60.0), real(50.0), real(50.0), real(60.0), real(50.0),
    real(60.0), real(45.0), real(10.0), real(20.0), real(40.0), real(2.0), real(5.0), real(0.0),
    real(0.0), real(0.0),
};
inline constexpr real lai0_nlcd50[50] = {
    real(0.0), real(0.1), real(3.0), real(3.0), real(3.0), real(3.0), real(1.0), real(0.5),
    real(5.0), real(4.0), real(5.0), real(2.0), real(2.5), real(2.5), real(2.0), real(1.0),
    real(1.0), real(1.0), real(3.0), real(3.0), real(5.0), real(5.0), real(3.0), real(5.0),
    real(3.0), real(2.0), real(2.0), real(2.0), real(1.0), real(1.0), real(0.0), real(4.0),
    real(5.0), real(5.0), real(5.0), real(5.0), real(3.0), real(2.5), real(2.5), real(2.0),
    real(2.5), real(3.0), real(3.0), real(3.0), real(3.0), real(0.1), real(1.0), real(0.0),
    real(0.0), real(0.0),
};
inline constexpr real laimn0_nlcd50[50] = {
    real(0.0), real(0.1), real(1.0), real(1.0), real(1.0), real(1.0), real(0.5), real(0.2),
    real(1.0), real(3.0), real(2.0), real(1.0), real(1.0), real(1.0), real(1.0), real(1.0),
    real(1.0), real(1.0), real(1.0), real(0.5), real(2.0), real(2.0), real(1.0), real(2.0),
    real(1.0), real(1.0), real(1.0), real(1.0), real(0.5), real(0.5), real(0.0), real(3.0),
    real(4.0), real(1.0), real(1.0), real(2.0), real(1.0), real(1.0), real(1.0), real(1.0),
    real(1.0), real(1.0), real(0.5), real(1.0), real(1.0), real(0.1), real(0.5), real(0.0),
    real(0.0), real(0.0),
};
inline constexpr real snup0_nlcd50[50] = {
    real(0.01), real(0.02), real(0.04), real(0.04), real(0.04), real(0.04), real(0.02), real(0.02),
    real(0.08), real(0.08), real(0.08), real(0.04), real(0.04), real(0.04), real(0.01), real(0.01),
    real(0.01), real(0.02), real(0.04), real(0.04), real(0.08), real(0.08), real(0.04), real(0.08),
    real(0.04), real(0.04), real(0.06), real(0.06), real(0.02), real(0.02), real(0.08), real(0.08),
    real(0.08), real(0.08), real(0.08), real(0.08), real(0.03), real(0.035), real(0.03), real(0.04),
    real(0.04), real(0.015), real(0.04), real(0.04), real(0.04), real(0.02), real(0.02), real(0.01),
    real(0.01), real(0.01),
};
inline constexpr real albf_nlcd50[50] = {
    real(8.0), real(60.0), real(12.0), real(11.0), real(10.0), real(10.0), real(20.0), real(35.0),
    real(15.0), real(10.0), real(13.0), real(20.0), real(20.0), real(19.0), real(23.0), real(20.0),
    real(20.0), real(15.0), real(18.0), real(18.0), real(15.0), real(15.0), real(15.0), real(15.0),
    real(15.0), real(18.0), real(18.0), real(18.0), real(10.0), real(10.0), real(8.0), real(12.0),
    real(12.0), real(14.0), real(16.0), real(13.0), real(22.0), real(20.0), real(22.0), real(20.0),
    real(19.0), real(14.0), real(18.0), real(11.0), real(18.0), real(60.0), real(25.0), real(8.0),
    real(8.0), real(8.0),
};
inline constexpr real snoalb_nlcd50[50] = {
    real(70.0), real(82.0), real(60.0), real(46.0), real(43.0), real(40.0), real(75.0), real(75.0),
    real(40.0), real(30.0), real(35.0), real(65.0), real(60.0), real(70.0), real(60.0), real(60.0),
    real(60.0), real(75.0), real(68.0), real(66.0), real(40.0), real(40.0), real(50.0), real(50.0),
    real(50.0), real(59.0), real(59.0), real(59.0), real(50.0), real(50.0), real(8.0), real(30.0),
    real(30.0), real(40.0), real(40.0), real(35.0), real(50.0), real(60.0), real(50.0), real(50.0),
    real(70.0), real(59.0), real(66.0), real(46.0), real(68.0), real(82.0), real(75.0), real(8.0),
    real(60.0), real(75.0),
};

inline constexpr real rsmin_nlcd40[40] = {
    real(175.0), real(120.0), real(175.0), real(200.0), real(200.0), real(200.0), real(200.0), real(150.0),
    real(120.0), real(100.0), real(200.0), real(70.0), real(150.0), real(100.0), real(9999.0), real(100.0),
    real(9999.0), real(175.0), real(120.0), real(100.0), real(9999.0), real(9999.0), real(120.0), real(120.0),
    real(140.0), real(160.0), real(100.0), real(200.0), real(175.0), real(200.0), real(200.0), real(200.0),
    real(100.0), real(100.0), real(100.0), real(100.0), real(80.0), real(70.0), real(200.0), real(120.0),
};
inline constexpr real z00_nlcd40[40] = {
    real(100.0), real(90.0), real(100.0), real(100.0), real(100.0), real(15.0), real(15.0), real(25.0),
    real(15.0), real(7.0), real(20.0), real(10.0), real(80.0), real(30.0), real(1.2), real(5.0),
    real(0.1), real(30.0), real(15.0), real(10.0), real(0.10), real(1.20), real(30.0), real(80.0),
    real(120.0), real(200.0), real(5.0), real(100.0), real(100.0), real(100.0), real(10.0), real(15.0),
    real(7.0), real(7.0), real(5.0), real(5.0), real(7.0), real(10.0), real(55.0), real(11.0),
};
inline constexpr real veg0_nlcd40[40] = {
    real(93.0), real(92.0), real(60.0), real(91.0), real(92.0), real(40.0), real(20.0), real(70.0),
    real(70.0), real(50.0), real(65.0), real(90.0), real(5.0), real(80.0), real(0.1), real(0.5),
    real(0.0), real(70.0), real(40.0), real(20.0), real(0.0), real(0.1), real(25.0), real(15.0),
    real(5.0), real(1.0), real(0.5), real(91.0), real(93.0), real(92.0), real(15.0), real(20.0),
    real(50.0), real(30.0), real(20.0), real(20.0), real(80.0), real(90.0), real(92.0), real(50.0),
};
inline constexpr real vegmn0_nlcd40[40] = {
    real(93.0), real(92.0), real(60.0), real(91.0), real(92.0), real(20.0), real(10.0), real(60.0),
    real(40.0), real(20.0), real(35.0), real(20.0), real(5.0), real(40.0), real(0.1), real(0.5),
    real(0.0), real(50.0), real(20.0), real(5.0), real(0.0), real(0.1), real(25.0), real(15.0),
    real(5.0), real(1.0), real(0.5), real(91.0), real(93.0), real(92.0), real(10.0), real(10.0),
    real(20.0), real(20.0), real(20.0), real(20.0), real(10.0), real(10.0), real(50.0), real(30.0),
};
inline constexpr real lai0_nlcd40[40] = {
    real(5.5), real(6.0), real(3.0), real(6.0), real(5.5), real(1.5), real(1.5), real(2.3),
    real(1.5), real(1.5), real(2.5), real(3.5), real(2.0), real(3.5), real(0.1), real(0.2),
    real(0.0), real(3.4), real(2.4), real(1.4), real(0.0), real(0.1), real(5.5), real(3.0),
    real(2.5), real(2.5), real(0.2), real(6.0), real(5.5), real(5.5), real(1.0), real(1.5),
    real(2.0), real(2.0), real(1.0), real(1.0), real(3.5), real(4.0), real(5.5), real(3.0),
};
inline constexpr real laimn0_nlcd40[40] = {
    real(3.5), real(3.5), real(1.5), real(2.0), real(2.5), real(1.0), real(1.3), real(2.0),
    real(1.5), real(1.5), real(2.0), real(1.5), real(1.5), real(1.5), real(0.1), real(0.1),
    real(0.0), real(2.0), real(1.0), real(0.1), real(0.0), real(0.1), real(1.7), real(1.7),
    real(1.7), real(2.0), real(0.1), real(2.0), real(3.5), real(2.5), real(1.0), real(1.3),
    real(1.5), real(1.5), real(1.0), real(1.0), real(1.5), real(1.5), real(2.2), real(2.0),
};
inline constexpr real snup0_nlcd40[40] = {
    real(0.08), real(0.08), real(0.08), real(0.08), real(0.08), real(0.03), real(0.035), real(0.03),
    real(0.04), real(0.04), real(0.08), real(0.04), real(0.04), real(0.04), real(0.02), real(0.02),
    real(0.01), real(0.80), real(0.40), real(0.015), real(0.01), real(0.02), real(0.04), real(0.04),
    real(0.04), real(0.04), real(0.02), real(0.08), real(0.08), real(0.08), real(0.04), real(0.04),
    real(0.04), real(0.01), real(0.01), real(0.01), real(0.04), real(0.04), real(0.08), real(0.04),
};
inline constexpr real albf_nlcd40[40] = {
    real(12.0), real(12.0), real(14.0), real(16.0), real(13.0), real(22.0), real(20.0), real(22.0),
    real(20.0), real(19.0), real(17.0), real(18.0), real(11.0), real(18.0), real(60.0), real(25.0),
    real(8.0), real(15.0), real(15.0), real(25.0), real(8.0), real(60.0), real(12.0), real(11.0),
    real(10.0), real(10.0), real(20.0), real(15.0), real(12.0), real(13.0), real(20.0), real(20.0),
    real(19.0), real(23.0), real(20.0), real(20.0), real(18.0), real(18.0), real(15.0), real(18.0),
};
inline constexpr real snoalb_nlcd40[40] = {
    real(30.0), real(30.0), real(30.0), real(40.0), real(35.0), real(50.0), real(60.0), real(50.0),
    real(50.0), real(70.0), real(50.0), real(66.0), real(46.0), real(68.0), real(82.0), real(75.0),
    real(8.0), real(45.0), real(50.0), real(75.0), real(8.0), real(82.0), real(60.0), real(46.0),
    real(43.0), real(40.0), real(75.0), real(40.0), real(30.0), real(35.0), real(65.0), real(60.0),
    real(70.0), real(60.0), real(60.0), real(60.0), real(68.0), real(66.0), real(40.0), real(50.0),
};

inline constexpr real rsmin_usgs[24] = {
    real(150.0), real(70.0), real(60.0), real(70.0), real(80.0), real(180.0), real(100.0), real(200.0),
    real(150.0), real(120.0), real(200.0), real(175.0), real(120.0), real(175.0), real(200.0), real(9999.0),
    real(164.0), real(200.0), real(100.0), real(150.0), real(200.0), real(150.0), real(100.0), real(300.0),
};
inline constexpr real z00_usgs[24] = {
    real(50.0), real(10.0), real(10.0), real(10.0), real(10.0), real(40.0), real(7.0), real(20.0),
    real(20.0), real(20.0), real(50.0), real(50.0), real(40.0), real(50.0), real(50.0), real(0.1),
    real(15.0), real(45.0), real(5.0), real(10.0), real(10.0), real(5.0), real(5.0), real(5.0),
};
inline constexpr real veg0_usgs[24] = {
    real(40.0), real(95.0), real(95.0), real(95.0), real(95.0), real(95.0), real(95.0), real(70.0),
    real(85.0), real(80.0), real(95.0), real(95.0), real(95.0), real(90.0), real(95.0), real(0.00),
    real(60.0), real(90.0), real(10.0), real(20.0), real(30.0), real(20.0), real(5.0), real(5.0),
};
inline constexpr real vegmn0_usgs[24] = {
    real(20.0), real(15.0), real(10.0), real(15.0), real(35.0), real(40.0), real(70.0), real(50.0),
    real(60.0), real(60.0), real(50.0), real(50.0), real(85.0), real(80.0), real(60.0), real(0.0),
    real(40.0), real(80.0), real(5.0), real(10.0), real(10.0), real(5.0), real(2.0), real(2.0),
};
inline constexpr real lai0_usgs[24] = {
    real(2.0), real(3.0), real(3.0), real(3.0), real(2.5), real(4.0), real(2.5), real(3.0),
    real(3.0), real(2.0), real(5.0), real(5.0), real(5.0), real(4.0), real(5.0), real(0.0),
    real(2.0), real(5.0), real(0.50), real(1.0), real(1.0), real(1.0), real(0.1), real(0.1),
};
inline constexpr real laimn0_usgs[24] = {
    real(0.50), real(0.50), real(0.50), real(0.50), real(1.0), real(1.5), real(1.0), real(1.0),
    real(1.0), real(1.0), real(1.0), real(1.0), real(4.0), real(3.0), real(2.0), real(0.0),
    real(1.0), real(3.0), real(0.20), real(0.50), real(0.50), real(0.50), real(0.10), real(0.10),
};
inline constexpr real snup0_usgs[24] = {
    real(0.04), real(0.04), real(0.04), real(0.04), real(0.04), real(0.04), real(0.04), real(0.03),
    real(0.035), real(0.04), real(0.08), real(0.08), real(0.08), real(0.08), real(0.08), real(0.01),
    real(0.01), real(0.01), real(0.02), real(0.02), real(0.025), real(0.025), real(0.025), real(0.02),
};
inline constexpr real albf_usgs[24] = {
    real(15.0), real(17.0), real(18.0), real(18.0), real(18.0), real(16.0), real(19.0), real(22.0),
    real(20.0), real(20.0), real(16.0), real(14.0), real(12.0), real(12.0), real(13.0), real(8.0),
    real(14.0), real(14.0), real(25.0), real(15.0), real(15.0), real(15.0), real(25.0), real(55.0),
};
inline constexpr real snoalb_usgs[24] = {
    real(46.0), real(66.0), real(66.0), real(66.0), real(70.0), real(50.0), real(70.0), real(50.0),
    real(60.0), real(50.0), real(40.0), real(40.0), real(40.0), real(30.0), real(35.0), real(8.0),
    real(50.0), real(40.0), real(75.0), real(55.0), real(60.0), real(60.0), real(75.0), real(82.0),
};

inline constexpr real rsmin_usgs28[28] = {
    real(150.0), real(70.0), real(60.0), real(70.0), real(80.0), real(180.0), real(100.0), real(200.0),
    real(150.0), real(120.0), real(200.0), real(175.0), real(120.0), real(175.0), real(200.0), real(9999.0),
    real(164.0), real(200.0), real(100.0), real(150.0), real(200.0), real(150.0), real(100.0), real(300.0),
    real(100.0), real(100.0), real(100.0), real(100.0),
};
inline constexpr real z00_usgs28[28] = {
    real(50.0), real(10.0), real(10.0), real(10.0), real(10.0), real(40.0), real(7.0), real(20.0),
    real(20.0), real(20.0), real(50.0), real(50.0), real(40.0), real(50.0), real(50.0), real(0.1),
    real(15.0), real(45.0), real(5.0), real(10.0), real(10.0), real(5.0), real(5.0), real(5.0),
    real(5.0), real(5.0), real(5.0), real(5.0),
};
inline constexpr real veg0_usgs28[28] = {
    real(40.0), real(95.0), real(95.0), real(95.0), real(95.0), real(95.0), real(95.0), real(70.0),
    real(85.0), real(80.0), real(95.0), real(95.0), real(95.0), real(90.0), real(95.0), real(0.00),
    real(60.0), real(90.0), real(10.0), real(20.0), real(30.0), real(20.0), real(5.0), real(5.0),
    real(5.0), real(5.0), real(5.0), real(5.0),
};
inline constexpr real vegmn0_usgs28[28] = {
    real(20.0), real(15.0), real(10.0), real(15.0), real(35.0), real(40.0), real(70.0), real(50.0),
    real(60.0), real(60.0), real(50.0), real(50.0), real(85.0), real(80.0), real(60.0), real(0.0),
    real(40.0), real(80.0), real(5.0), real(10.0), real(10.0), real(5.0), real(2.0), real(2.0),
    real(2.0), real(2.0), real(2.0), real(2.0),
};
inline constexpr real lai0_usgs28[28] = {
    real(2.0), real(3.0), real(3.0), real(3.0), real(2.5), real(4.0), real(2.5), real(3.0),
    real(3.0), real(2.0), real(5.0), real(5.0), real(5.0), real(4.0), real(5.0), real(0.0),
    real(2.0), real(5.0), real(0.50), real(1.0), real(1.0), real(1.0), real(0.1), real(0.1),
    real(0.1), real(0.1), real(0.1), real(0.1),
};
inline constexpr real laimn0_usgs28[28] = {
    real(0.50), real(0.50), real(0.50), real(0.50), real(1.0), real(1.5), real(1.0), real(1.0),
    real(1.0), real(1.0), real(1.0), real(1.0), real(4.0), real(3.0), real(2.0), real(0.0),
    real(1.0), real(3.0), real(0.20), real(0.50), real(0.50), real(0.50), real(0.10), real(0.10),
    real(0.10), real(0.10), real(0.10), real(0.10),
};
inline constexpr real snup0_usgs28[28] = {
    real(0.04), real(0.04), real(0.04), real(0.04), real(0.04), real(0.04), real(0.04), real(0.03),
    real(0.035), real(0.04), real(0.08), real(0.08), real(0.08), real(0.08), real(0.08), real(0.01),
    real(0.01), real(0.01), real(0.02), real(0.02), real(0.025), real(0.025), real(0.025), real(0.02),
    real(0.02), real(0.02), real(0.02), real(0.02),
};
inline constexpr real albf_usgs28[28] = {
    real(15.0), real(17.0), real(18.0), real(18.0), real(18.0), real(16.0), real(19.0), real(22.0),
    real(20.0), real(20.0), real(16.0), real(14.0), real(12.0), real(12.0), real(13.0), real(8.0),
    real(14.0), real(14.0), real(25.0), real(15.0), real(15.0), real(15.0), real(25.0), real(55.0),
    real(25.0), real(10.0), real(50.0), real(50.0),
};
inline constexpr real snoalb_usgs28[28] = {
    real(46.0), real(66.0), real(66.0), real(66.0), real(70.0), real(50.0), real(70.0), real(50.0),
    real(60.0), real(50.0), real(40.0), real(40.0), real(40.0), real(30.0), real(35.0), real(8.0),
    real(50.0), real(40.0), real(75.0), real(55.0), real(60.0), real(60.0), real(75.0), real(82.0),
    real(75.0), real(75.0), real(75.0), real(75.0),
};

}  // namespace cppwrf::phys::pxlsm
