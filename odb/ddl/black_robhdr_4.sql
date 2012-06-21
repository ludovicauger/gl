//
//-- ODB/SQL file 'black_robhdr_4.sql'
//
//   Last updated:  17-May-2001
//

READONLY; // Except entries those marked with  UPDATED

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_robhdr_4 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                // r/o
         body.len,                     // r/o
	     obstype,                      // r/o
//       obschar,                      // r/o
         codetype,                    // r/o
         insttype,              // r/o
         retrtype,               // r/o
         areatype,                    // r/o
	     date,                         // r/o
	     time,                         // r/o
         status  UPDATED,              // possibly updated (in ECMA)
    	 blacklist  UPDATED,           // possibly updated (in ECMA)
         event2@hdr,                   // r/o
         sensor,                       // r/o
         fov,                          // r/o
         zenith,                       // r/o
         solar_zenith,                 // r/o
         stalt,                        // r/o
         lat, lon,                     // r/o
         modoro,                       // r/o
         statid,                       // r/o
         predictor[1:16] UPDATED,              // possibly updated
  FROM   index, hdr, sat, atovs, atovs_pred
  WHERE	 (obstype = $satem)
    AND  (codetype = $atovs)
//  AND  (obschar.codetype = $atovs)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
