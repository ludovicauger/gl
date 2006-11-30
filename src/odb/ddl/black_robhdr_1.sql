//
//-- ODB/SQL file 'black_robhdr_1.sql'
//
//   Last updated:  02-Feb-2005
//

READONLY; // Except entries those marked with  UPDATED

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_robhdr_1 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                // r/o
         body.len,                     // r/o
	     obstype,                  // r/o
	     codetype,                 // r/o
	     insttype,                 // r/o
	     retrtype,                 // r/o
	     areatype,                 // r/o
	     date,                     // r/o
	     time,                     // r/o
         sonde_type,                   // r/o
         status  UPDATED,              // possibly updated (in ECMA)
	 blacklist  UPDATED,           // possibly updated (in ECMA)
         stalt,                        // r/o
         lat, lon,                     // r/o
         modoro,                       // r/o
         statid,                       // r/o
  FROM   timeslot_index, index, hdr
  WHERE	 ( 
           obstype IN ($synop, $airep, $dribu, $temp, $pilot, $paob)
           OR  
           ((obstype = $satem) AND codetype IN ($satem500, $satem250))
	 )
    AND  (kset = $kset)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
