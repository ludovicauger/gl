//
//-- ODB/SQL file 'decis_robody_4.sql'
//
//   Last updated:  24-May-2000
//

SET $kset = -1;
SET $tslot = -1;

CREATE VIEW decis_robody_4 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         varno,                        // r/o
         event1@body,                  // possibly updated (in ECMA)
         status@body,                  // possibly updated (in ECMA)
         invresid_1,                   // r/o
         obsvalue,                     // r/o
  FROM   index, hdr, sat, scatt, body, errstat, update, scatt_body
  WHERE	 (obstype = $scatt)
    AND	 (kset = $kset OR $kset = -1)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
