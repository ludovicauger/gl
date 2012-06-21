//
//-- ODB/SQL file 'black_robhdr_4.sql'
//
//   Last updated:  24-Oct-2000
//

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_robhdr_4 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob,                        // r/o
         body.len,                     // r/o
	     obstype,                      // r/o
	     obschar,                      // r/o
	     date,                         // r/o
	     time,                         // r/o
         status,                       // possibly updated (in ECMA)
	 blacklist,                    // possibly updated (in ECMA)
         sensor,                       // r/o
         fov,                          // r/o
         zenith,                       // r/o
         stalt,                        // r/o
         lat, lon,                     // r/o
         modoro,                       // r/o
         statid,                       // r/o
         predictor[1:16],              // possibly updated
  FROM   index, hdr, sat, atovs, atovs_pred
  WHERE	 (obstype = $satem)
    AND  (obschar.codetype = $atovs)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
