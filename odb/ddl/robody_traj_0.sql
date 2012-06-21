//
//-- ODB/SQL file 'robody_traj_0.sql'
//
//   Last updated:  19-Jan-2000
//

SET $kset = 0;

CREATE VIEW robody_traj_0 AS           // For trajectory NUPTRA = 0
  SELECT entryno, varno,               // r/o
         anflag,                       // possibly updated
         event1@body, status@body,     // possibly updated
         an_depar, fg_depar,           // possibly updated
         hires[1], lores[1],           // possibly updated
         initial[1], final[1],         // possibly updated
         fg_check[1:2],                // possibly updated
         final_obs_error, fg_error,    // r/o
         pers_error,                   // r/o
         obsvalue,                     // r/o
         press, press_rl,              // r/o
         biascorr,                     // r/o
  FROM   index, hdr, body, update, errstat
  WHERE	 kset = $kset
;
