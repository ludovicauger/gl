//
//-- ODB/SQL file 'robody_tc.sql'
//
//   Last updated:  19-Jan-2000
//

SET $obstype = 0;

CREATE VIEW robody_tc AS     // Time correlation; ROBODY-part
  SELECT event1@body,        // possibly updated
         status@body,        // possibly updated
         anflag,             // possibly updated
         entryno, varno,     // r/o
         fg_check[1:2],      // possibly updated
         initial[1:$NMXUPD], // possibly updated
         press,              // r/o
         final_obs_error,    // r/o
         fg_error,           // r/o
    FROM index, hdr, body, update, errstat
   WHERE obstype = $synop
      OR obstype = $dribu
;
