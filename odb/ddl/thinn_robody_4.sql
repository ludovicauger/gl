//
//-- ODB/SQL file 'thinn_robody_4.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;

CREATE VIEW thinn_robody_4 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body,                  // r/o
         press,                        // r/o
  FROM   index, hdr, body, errstat, update
  WHERE	 (obstype = $satob)
    AND  ((obschar.codetype =  88)
    OR    (obschar.codetype =  89)
    OR    (obschar.codetype =  90))
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
//  AND  (status.active@hdr = 1) AND (tslot = $tslot)
;
