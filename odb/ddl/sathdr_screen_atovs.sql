//
//-- ODB/SQL file 'sathdr_screen_atovs.sql'
//
//   Last updated:  17-May-2001
//

SET $kset = 0;

CREATE VIEW sathdr_screen_atovs AS
  SELECT seqno  READONLY,                   // r/o; MUST BECOME FIRST
         fov  READONLY,                     // r/o
         zenith  READONLY,                  // r/o
         bearing_azimuth  READONLY,         // r/o
         predictor[1:16],         // possibly updated
         skintemp[1:$NMXUPD],     // possibly updated
         cldptop[1:3],            // possibly updated
         cldne[1:3],              // possibly updated
         solar_zenith   READONLY,      // r/o
         solar_azimuth  READONLY,      // r/o
         co2bg_s,
         co2er_s,
         co2aner_s,
         co2inc_s,
         co2_s[1:$NMXUPD],
         co2bg_t,
         co2er_t,
         co2aner_t,
         co2inc_t,
         co2_t[1:$NMXUPD],
         tropo,
         ctopbg,
         ctoper,
         ctopinc,
         ctop[1:$NMXUPD],
         camtbg,
         camter,
         camtinc,
         camt[1:$NMXUPD],
         clw,
         ciw,
    FROM index, hdr, sat, atovs, atovs_pred
   WHERE kset = $kset
     AND obstype = $satem 
     AND codetype = $atovs
;
