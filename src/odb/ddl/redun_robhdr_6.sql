//
//-- ODB/SQL file 'redun_robhdr_6.sql'
//
//   Last updated:  02-Feb-2005
//

READONLY;

SET $tslot = -1;

CREATE VIEW redun_robhdr_6 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                // r/o
         body.len,                     // r/o
         date,                         // r/o
         time,                         // r/o
         obstype,                      // r/o
         codetype,                     // r/o
         insttype,                     // r/o
         retrtype,                     // r/o
         areatype,                     // r/o
         status  UPDATED,              // possibly updated (in ECMA)
         event1  UPDATED,              // possibly updated (in ECMA)
         statid,                       // r/o
         trlat,                        // r/o
         trlon,                        // r/o
	 lat, lon,                     // r/o
  FROM   timeslot_index, index, hdr
  WHERE	 obstype IN ($temp, $pilot)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
