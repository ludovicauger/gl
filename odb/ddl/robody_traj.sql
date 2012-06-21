
//
//-- ODB/SQL file 'robody_traj.sql'
//
//   Last updated:  21-May-2001
//

SET $kset = 0;

CREATE VIEW robody_traj AS    
  SELECT entryno, varno,               // r/o
         anflag,                       // possibly updated
         event1@body, status@body,     // possibly updated
         an_depar, fg_depar,           // possibly updated
         hires[1:$NMXUPD], lores[1:$NMXUPD],           // possibly updated
         initial[1:$NMXUPD], final[1:$NMXUPD],         // possibly updated
         fg_check[1:2],                // possibly updated
         final_obs_error, fg_error,    // r/o
         pers_error,                   // r/o
         obsvalue,                     // r/o
         press, press_rl,              // r/o
         biascorr,                     // r/o
  FROM   index, hdr, body, update, errstat
  WHERE	 kset = $kset
;
