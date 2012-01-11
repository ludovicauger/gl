//
//-- ODB/SQL file 'black_robody_9.sql'
//
//   Last modified:  02-Feb-2005
//

READONLY; // Except entries those marked with  UPDATED

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_robody_9 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         datum_status@body  UPDATED,         // possibly updated (in ECMA)
         datum_blacklist@body  UPDATED,      // possibly updated (in ECMA)
         datum_anflag  UPDATED,              // possibly updated (in ECMA)
         datum_event1@body  UPDATED,         // possibly updated (in ECMA)
         vertco_type,                  // r/o
         varno,                        // r/o
         ppcode,                       // r/o
         vertco_reference_1@body,      // r/o
         vertco_reference_2,           // r/o
         obsvalue,                     // r/o
         fg_depar,                     // r/o
         final_obs_error,              // r/o
         fg_error,                     // r/o
         elevation,                    // r/o
  FROM   timeslot_index, index, hdr, body, errstat, radar_body
  WHERE	 (obstype = $radar)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND timeslot@timeslot_index > 0) OR (timeslot@timeslot_index == $tslot))
;
