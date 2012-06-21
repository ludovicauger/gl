//
//-- ODB/SQL file 'redun_robhdr_5.sql'
//
//   Last updated:  07-Mar-2003
//

READONLY;

SET $tslot = -1;

CREATE VIEW redun_robhdr_5 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                        // r/o
         body.len,                     // r/o
	     date,                         // r/o
	     time,                         // r/o
//       obschar,                      // r/o
         codetype,                    // r/o
         insttype,              // r/o
         retrtype,               // r/o
         areatype,                    // r/o
         obstype,                      // r/o
         event1  UPDATED,              // possibly updated (in ECMA)
         status  UPDATED,              // possibly updated (in ECMA)
         lat, lon,                     // r/o
         trlat, trlon,                 // r/o
         statid,                       // r/o
  FROM   index, hdr
  WHERE	 (obstype = $dribu)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
