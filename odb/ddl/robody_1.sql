//
//-- ODB/SQL file 'robody_1.sql'
//
//   Last updated:  19-Jan-2000
//

SET $kset = 0;

CREATE VIEW robody_1 AS                // For NUPTRA = 1 i.e. NUPTRA + 1 = 2
  SELECT entryno, varno,               // r/o
         anflag,                       // possibly updated
	 event1@body, status@body,     // possibly updated
         an_depar, fg_depar,           // possibly updated
         hires[2], lores[2],           // possibly updated
         initial[2], final[2],         // possibly updated
         fg_check[1:2],                // possibly updated
	 obsvalue,                     // r/o
	 final_obs_error, fg_error,    // r/o
         pers_error,                   // r/o
         press, press_rl,              // r/o
         biascorr,                     // r/o
  FROM   index, hdr, body, update, errstat
  WHERE	 kset = $kset
;
