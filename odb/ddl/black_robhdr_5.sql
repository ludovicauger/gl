//
//-- ODB/SQL file 'black_robhdr_5.sql'
//
//   Last updated:  17-May-2001
//

READONLY; // Except entries those marked with  UPDATED

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_robhdr_5 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                       // r/o
         body.len,                     // r/o
	     obstype,                      // r/o
	     obschar,                      // r/o
	     date,                         // r/o
	     time,                         // r/o
         status  UPDATED,                       // possibly updated (in ECMA)
	 blacklist  UPDATED,                    // possibly updated (in ECMA)
         dataproc,                     // r/o
         loc_counter,                  // r/o
         stalt,                        // r/o
         lat, lon,                     // r/o
         modoro,                       // r/o
         statid,                       // r/o
  FROM   index, hdr, sat, rtovs
  WHERE	 (obstype = $satem)
    AND   ((obschar.codetype = $rtovs) OR (obschar.codetype = $tovs))
    AND  (kset = $kset)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
