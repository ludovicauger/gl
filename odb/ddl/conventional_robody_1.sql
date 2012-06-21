//
//-- ODB/SQL file 'conventional_robody_1.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;

CREATE VIEW conventional_robody_1 AS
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
//         aux[1:$NUMAUX]@body,          // possibly updated (syntax error; must be fixed)
         aux[1:$NUMAUX],          // possibly updated (workaround for now)
         final_obs_error,              // possibly updated
         obs_error,                    // possibly updated
         pers_error,                   // possibly updated
         repres_error,                 // possibly updated
         fg_error,                     // possibly updated
         fg_check[1:2],                // possibly updated
         fg_depar,                     // possibly updated
         an_depar,                     // possibly updated
  FROM   index, hdr, body, errstat
  WHERE  ((obstype = $synop)
     OR   (obstype = $airep)
     OR   (obstype = $dribu)
     OR   (obstype = $temp)
     OR   (obstype = $pilot)
     OR   (obstype = $paob))
    AND	 (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
