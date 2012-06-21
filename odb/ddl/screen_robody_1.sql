//
//-- ODB/SQL file 'screen_robody_1.sql'
//
//   Last updated:  17-May-2001
//

READONLY; // For printing statistics only

SET $tslot = -1;

CREATE VIEW screen_robody_1 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         event1@body,                  // r/o
         status@body,                  // r/o
         varno,                        // r/o
         fg_depar,                     // r/o
  FROM   index, hdr, body, errstat
  WHERE  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
