//
//-- ODB/SQL file 'black_robhdr_6.sql'
//
//   Last updated:  17-May-2001
//

READONLY; // Except entries those marked with  UPDATED

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_robhdr_6 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                       // r/o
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
         stalt,                        // r/o
         lat, lon,                     // r/o
         modoro,                       // r/o
         statid,                       // r/o
  FROM   index, hdr
  WHERE	 (obstype = $satem)
    AND  (codetype = $ssmi)
//  AND  (obschar.codetype = $ssmi)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
