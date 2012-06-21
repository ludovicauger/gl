//
//-- ODB/SQL file 'robody_mwave_get_screen_ssmi.sql'
//

READONLY;

SET $hdr_min = 999;
SET $hdr_max = 0;

CREATE VIEW robody_mwave_get_screen_ssmi AS

  SELECT seqno,         // MDBONM (used to build MLNKH2B)
         varno,         // MDBVNM (just is case we need this)
         vertco_type,   // MDBVCO (just is case we need this)
         anflag,        // MDBFLG
         press@body,    // MDBPPP
         obsvalue,      // MDBVAR
         tbvaluetl,     // MDBTBVTL   body
         tbvaluead,     // MDBTBVAD   body

  FROM   timeslot_index, index, hdr, body

  WHERE  (timeslot BETWEEN $hdr_min AND $hdr_max) AND codetype == 215 AND obstype == 7 AND varno == 119 AND (sensor == 6 OR sensor == 10 OR sensor == 9 OR sensor == 17)
;
