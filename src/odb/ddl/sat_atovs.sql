//
//-- ODB/SQL file 'sat_atovs.sql'
//
//   Last updated:  07-Nov-2002
//

SET $tslot = -1;
SET $kset = 0;

CREATE VIEW sat_atovs AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
         cldcover READONLY,       // r/o; MUST BECOME FIRST
         avhrr_num_clusters READONLY,
         avhrr_mean_ir READONLY,
         avhrr_stddev_ir READONLY,
         predictor[13:16],        // possibly updated
         cldptop[1:3],            // possibly updated
         cldne[1:3],              // possibly updated
         skintemp[1:$NMXUPD],     // possibly updated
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
         fov  READONLY,               // r/o
         zenith  READONLY,             // r/o
         bearing_azimuth  READONLY,    // r/o
         solar_zenith  READONLY,       // r/o
         solar_azimuth  READONLY,      // r/o
    FROM timeslot_index, index, hdr, sat, atovs, atovs_pred
   WHERE (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
     AND kset = $kset
     AND obstype = $satem 
     AND codetype = $atovs
;
