//
//-- ODB/SQL file 'black_robhdr_2.sql'
//
//   Last updated:  02-Feb-2005
//

READONLY; // Except entries those marked with  UPDATED

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_robhdr_2 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                // r/o
         body.len,                     // r/o
	     obstype,                  // r/o
         codetype,                     // r/o
         insttype,                     // r/o
         retrtype,                     // r/o
         areatype,                     // r/o
	     date,                     // r/o
	     time,                     // r/o
         status  UPDATED,              // possibly updated (in ECMA)
    	 blacklist  UPDATED,           // possibly updated (in ECMA)
         event1  UPDATED,              // possibly updated (in ECMA)
         comp_method,                  // r/o
         QI_1,                         // r/o
         QI_2,                         // r/o
         QI_3,                         // r/o
         stalt,                        // r/o
         lat, lon,                     // r/o
         modoro,                       // r/o
         statid,                       // r/o
  FROM   timeslot_index, index, hdr, sat, satob
  WHERE	 (obstype = $satob)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
