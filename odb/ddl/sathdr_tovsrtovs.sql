//
//-- ODB/SQL file 'sathdr_tovsrtovs.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;
// SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW sathdr_tovsrtovs AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
         satid,                   // r/o
         numchan,                 // r/o
         dataproc,                // r/o
         loc_counter,             // r/o
         vertsign[4],             // r/o
         cloud_cover,             // r/o
         landsea,                 // r/o
         iterno_1dvar,            // r/o
         error_1dvar,             // r/o
         channel_1dvar[0:1],      // r/o
         presat_flags,            // r/o
         iterno_conv_1dvar,       // r/o
         failure_1dvar,           // r/o
         solar_elevation,         // r/o
         ozone,                   // r/o
         press[2],                // r/o
         landsurf_height,         // r/o
         skintemp,                // r/o
  FROM   index, hdr, sat, rtovs
  WHERE	 obstype = $satem
    AND  (obschar.codetype = $tovs OR obschar.codetype = $rtovs)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
