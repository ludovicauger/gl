//
//-- ODB/SQL file 'decis_robody_3.sql'
//
//   Last updated:  17-May-2001
//

READONLY; // .. except those marked with  UPDATED

SET $tslot = -1;

CREATE VIEW decis_robody_3 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         event1@body  UPDATED,                  // possibly updated (in ECMA)
         status@body  UPDATED,                  // possibly updated (in ECMA)
         varno,                        // r/o
         press,                        // r/o
         fg_depar,                     // r/o
         fg_error,                     // r/o
  FROM   index, hdr, body, errstat
  WHERE	 (obstype = $airep)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
//WHERE	 (obstype = $airep) AND (status.active@hdr = 1) AND (tslot = $tslot)
;
