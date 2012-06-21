//
//-- ODB/SQL file 'robody_gp_get_ssmi.sql'
//

READONLY;

SET $tslot = -1;

CREATE VIEW robody_gp_get_ssmi AS

  SELECT seqno,         // MDBONM (used to build MLNKH2B)
         varno,         // MDBVNM (just is case we need this)
         vertco_type,   // MDBVCO (just is case we need this)
         anflag,        // MDBFLG
         press@body,    // MDBPPP
         obsvalue,      // MDBVAR

  FROM   timeslot_index, index, hdr, body

  WHERE  timeslot == $tslot AND  sensor == 6 AND codetype == 215 AND obstype == 7
    AND  varno = $rawbt           // Brightness temp. i.e. 119
//  AND  vertco_type = $tovs_cha  // Note: commented out for now
;
