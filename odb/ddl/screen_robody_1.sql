//
//-- ODB/SQL file 'screen_robody_1.sql'
//
//   Last updated:  02-Feb-2005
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
  FROM   timeslot_index, index, hdr, body, errstat
  WHERE  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
