//
//-- ODB/SQL file 'redun_robhdr_3.sql'
//
//   Last updated:  02-Feb-2005
//

READONLY;

SET $tslot = -1;

CREATE VIEW redun_robhdr_3 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                // r/o
         body.len,                     // r/o
	     date,                     // r/o
	     time,                     // r/o
         codetype,                     // r/o
         insttype,                     // r/o
         retrtype,                     // r/o
         areatype,                     // r/o
         obstype,                      // r/o
         event1  UPDATED,              // possibly updated (in ECMA)
         status  UPDATED,              // possibly updated (in ECMA)
         trlat, trlon,                 // r/o
	     lat, lon,                 // r/o
         statid,                       // r/o
  FROM   timeslot_index, index, hdr
  WHERE	 (obstype = $synop)
    AND  codetype IN (21 , 22, 23, 24)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
