//
//-- ODB/SQL file 'ozone_robody_1.sql'
//
//   Last updated:  02-Feb-2005
//

SET $tslot = -1;

CREATE VIEW ozone_robody_1 AS
  SELECT seqno  READONLY,              // r/o; MUST BECOME FIRST
         entryno,                      // possibly updated
         vertco_type,                  // possibly updated
         varno,                        // possibly updated
         level,                        // possibly updated
         event1@body,                  // possibly updated
         event2@body,                  // possibly updated
         status@body,                  // possibly updated
         anflag@body,                  // possibly updated
         rdbflag@body,                 // possibly updated
         ppcode@body,                  // r/o
         obsvalue,                     // possibly updated
         press,                        // possibly updated
         press_rl,                     // possibly updated
         final_obs_error,              // possibly updated
         obs_error,                    // possibly updated
         pers_error,                   // possibly updated
         repres_error,                 // possibly updated
         fg_error,                     // possibly updated
         fg_check[1:2],                // possibly updated
         fg_depar,                     // possibly updated
         an_depar,                     // possibly updated
         obs_ak_error,                 // possibly updated
//  FROM   timeslot_index, index, hdr, body, errstat
  FROM   timeslot_index, index, hdr, body, sat, reo3, reo3_body, errstat
  WHERE  obstype = $satem
    AND  codetype = $reo3
    AND	 (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
