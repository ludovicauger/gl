//
//-- ODB/SQL file 'ascatsm_robody_1.sql'
//
//   Last updated:  06-Jun-2007
//

UPDATED;

SET $tslot = -1;
SET $codetype = -1;
SET $sensor = -1;

CREATE VIEW ascatsm_robody_1 AS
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
         aux[1]@body,                  // possibly updated
         aux[2]@body,                  // possibly updated
  FROM   timeslot_index, index, hdr, body, errstat
  WHERE  obstype = $scatt
    AND  (($codetype == -1) OR (codetype == $codetype))
    AND  (($sensor == -1) OR (sensor == $sensor))
    AND         (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
