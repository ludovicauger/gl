//
//-- ODB/SQL file 'decis_robody_1.sql'
//
//   Last updated:  24-May-2000
//

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW decis_robody_1 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         event1@body,                  // possibly updated (in ECMA)
         status@body,                  // possibly updated (in ECMA)
         level,                        // r/o
         vertco_type,                  // r/o
         varno,                        // r/o
         ppcode,                       // r/o
         press,                        // possibly updated (in ECMA)
         obsvalue,                     // r/o
         fg_depar,                     // r/o
         pers_error,                   // r/o
         final_obs_error,              // possibly updated (in ECMA)
         obs_error,                    // possibly updated (in ECMA)
  FROM   index, hdr, body, errstat, update
  WHERE	 (kset = $kset)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
