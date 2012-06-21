//
//-- ODB/SQL file 'robody_screen.sql'
//
//   Last updated:  13-Apr-2000
//

SET $kset = 0;

CREATE VIEW robody_screen AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         anflag, varno,                // possibly updated
         event1@body,                  // possibly updated
    	 event2@body, status@body,     // possibly updated
         blacklist@body,               // possibly updated
         rdbflag@body,                 // possibly updated
         vertco_type@body,             // possibly updated
         final_obs_error,              // possibly updated
         obs_error,                    // possibly updated
         pers_error,                   // possibly updated
         obsvalue,                     // possibly updated
         fg_depar,                     // possibly updated
         press, press_rl,              // possibly updated
         biascorr,                     // possibly updated
	 lores[1],                     // possibly updated
  FROM   index, hdr, body, update, errstat
  WHERE	 kset = $kset
;
