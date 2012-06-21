//
//-- ODB/SQL file 'sathdr_level1cgeos.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;
// SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW sathdr_level1cgeos AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
         satid,                   // r/o
         scanline,                // r/o
         fov,                     // r/o
         vertsign[3:4],           // r/o
         landsea,                 // r/o
         iterno_1dvar,            // r/o
         error_1dvar,             // r/o
         channel_1dvar[0:1],      // r/o
         presat_flags,            // r/o
         iterno_conv_1dvar,       // r/o
         failure_1dvar,           // r/o
         station_height,          // r/o
         zenith,                  // r/o
         bearing_azimuth,         // r/o
         solar_zenith,            // r/o
         solar_azimuth,           // r/o
         cldptop[1:3],            // r/o
         cldne[1:3],              // r/o
         landsurf_height,         // r/o
         skintemp,                // r/o
         press_2,                 // r/o
  FROM   index, hdr, sat, atovs
  WHERE	 obstype = $satem
    AND  codetype = $rad1c
//  AND  obschar.codetype = $rad1c
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
