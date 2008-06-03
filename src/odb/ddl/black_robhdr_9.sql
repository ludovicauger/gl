//
//-- ODB/SQL file 'black_robhdr_9.sql'
//
//   Last updated:  06-April-2006
//   Sean Healy: copied from robhdr_8
//

READONLY; // Except entries those marked with  UPDATED

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_robhdr_9 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                // r/o
         body.len,                     // r/o
	 obstype,                      // r/o
         codetype,                     // r/o
         insttype,                     // r/o
         retrtype,                     // r/o
         areatype,                     // r/o
	 date,                         // r/o
	 time,                         // r/o
         status  UPDATED,              // possibly updated (in ECMA)
         blacklist  UPDATED,           // possibly updated (in ECMA)
         stalt,                        // r/o
         lat, lon,                     // r/o
         modoro,                       // r/o
         statid,                       // r/o
  FROM   timeslot_index, index, hdr
  WHERE	 (obstype = $radar)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
