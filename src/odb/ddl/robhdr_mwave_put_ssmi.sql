//
//-- ODB/SQL file 'robhdr_mwave_put_ssmi.sql'
//

SET $hdr_min = 999;
SET $hdr_max = 0;

CREATE VIEW robhdr_mwave_put_ssmi AS
  SELECT seqno,                       // r/o MUST BE FIRST hdr
         mapomm,                      // r/o MDB_MAPOMM_AT_INDEX index
         report_status,               // MDBRST hdr
         report_event1,               // MDBREV1 hdr
         gp_number,                   // MDB_GP_NUMBER hdr
         gp_dist,                     // MDB_GP_DIST
         fg_rain_rate,                // MDB_FG_RAIN_RATE
         fg_snow_rate,                // MDB_FG_SNOW_RATE
         fg_tcwv,                     // MDB_FG_TCWV
         fg_cwp,                      // MDB_FG_CWP
         fg_iwp,                      // MDB_FG_IWP
         fg_rwp,                      // MDB_FG_RWP
         fg_swp,                      // MDB_FG_SWP
         fg_rttov_cld_fraction,       // MDB_FG_RTTOV_CLD_FRAC
         an_rain_rate,                // MDB_AN_RAIN_RATE
         an_snow_rate,                // MDB_AN_SNOW_RATE
         an_tcwv,                     // MDB_AN_TCWV
         an_cwp,                      // MDB_AN_CWP
         an_iwp,                      // MDB_AN_IWP
         an_rwp,                      // MDB_AN_RWP
         an_swp,                      // MDB_AN_SWP
         an_rttov_cld_fraction,       // MDB_AN_RTTOV_CLD_FRAC
         gnorm_10mwind,               // MDB_GNORM_10MWIND
         gnorm_skintemp,              // MDB_GNORM_SKINTEMP
         gnorm_temp,                  // MDB_GNORM_TEMP
         gnorm_q,                     // MDB_GNORM_Q
         gnorm_rainflux,              // MDB_GNORM_RAINFLUX
         gnorm_snowflux,              // MDB_GNORM_SNOWFLUX
         gnorm_clw,                   // MDB_GNORM_CLW
         gnorm_ciw,                   // MDB_GNORM_CIW 
         gnorm_cc,                    // MDB_GNORM_CC
         ob_p19, fg_p19, an_p19,      // MDB_OB_P19, MDB_FG_P19, MDB_AN_P19
         ob_p37, fg_p37, an_p37,      // MDB_OB_P37, MDB_FG_P37, MDB_AN_P37
         satellite_identifier@sat,    // MDB_satid_AT_hdr
  FROM   timeslot_index, index, hdr, sat, radiance, allsky
  WHERE  (timeslot@timeslot_index BETWEEN $hdr_min AND $hdr_max) AND codetype == 215 AND obstype == 7 
     AND (sensor == 6 OR sensor == 10 OR sensor == 9 OR sensor == 17 OR sensor
== 43 OR sensor == 30)
;
