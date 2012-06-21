//
//-- ODB/SQL file 'black_robhdr_1.sql'
//
//   Last updated:  17-May-2001
//

READONLY; // Except entries those marked with  UPDATED

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_robhdr_1 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                       // r/o
         body.len,                     // r/o
	     obstype,                      // r/o
	     obschar,                      // r/o
	     date,                         // r/o
	     time,                         // r/o
         status  UPDATED,                       // possibly updated (in ECMA)
	 blacklist  UPDATED,                    // possibly updated (in ECMA)
         stalt,                        // r/o
         lat, lon,                     // r/o
         modoro,                       // r/o
         statid,                       // r/o
  FROM   index, hdr
  WHERE	 ((obstype = $synop)
     OR  (obstype = $airep)
     OR  (obstype = $dribu)
     OR  (obstype = $temp)
     OR  (obstype = $pilot)
     OR  ((obstype = $satem)
    AND   ((obschar.codetype = $satem500) OR (obschar.codetype = $satem250)))
     OR  (obstype = $paob))
    AND  (kset = $kset)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
