//
//-- ODB/SQL file 'sathdr_ssmitrmm.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;
// SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW sathdr_ssmitrmm AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
         satid,                   // r/o
         orbit,                   // r/o
         scanline,                // r/o
         scanpos,                 // r/o
         typesurf,                // r/o
         vertsign,                // r/o
         surftype,                // r/o
         QC_surftype,             // r/o
         iterno_conv_1dvar,       // r/o
         failure_1dvar,           // r/o
         date[1:3],               // r/o
         time[1:3],               // r/o
         surftype[1:3],           // r/o
         vertsign[1:3],           // r/o
         zenith,                  // r/o
         lat[1:3],                // r/o
         lon[1:3],                // r/o
         timequal[1:3],           // r/o
         scattering_1dvar,        // r/o
         scattering_indep,        // r/o
         rainrate_1dvar,          // r/o
         rainrate_indep,          // r/o
         tpw_1dvar,               // r/o
         tpw_indep,               // r/o
         wspeed_1dvar,            // r/o
         wspeed_indep,            // r/o
         clwpath_1dvar,           // r/o
         clwpath_indep,           // r/o
  FROM   index, hdr, sat, ssmi
  WHERE	 obstype = $satem
    AND  obschar.codetype = $ssmi
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
