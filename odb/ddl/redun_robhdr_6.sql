//
//-- ODB/SQL file 'redun_robhdr_6.sql'
//
//   Last updated:  07-Mar-2003
//

READONLY;

SET $tslot = -1;

CREATE VIEW redun_robhdr_6 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                       // r/o
         body.len,                     // r/o
         date,                         // r/o
         time,                         // r/o
         obstype,                      // r/o
//       obschar,                      // r/o
         codetype,                    // r/o
         insttype,              // r/o
         retrtype,               // r/o
         areatype,                    // r/o
         status  UPDATED,              // possibly updated (in ECMA)
         event1  UPDATED,              // possibly updated (in ECMA)
         statid,                       // r/o
         trlat,                        // r/o
         trlon,                        // r/o
	 lat, lon,
  FROM   index, hdr
  WHERE	 (obstype = $temp OR obstype = $pilot)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
