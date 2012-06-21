//
//-- ODB/SQL file 'decis_robhdr_3.sql'
//
//   Last updated:  07-Mar-2003
//

READONLY; // .. except those marked with  UPDATED

SET $tslot = -1;

CREATE VIEW decis_robhdr_3 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                       // r/o
         body.len,                     // r/o
	     date,                         // r/o
	     time,                         // r/o
//       obschar,                      // r/o
         codetype,                    // r/o
         insttype,              // r/o
         retrtype,               // r/o
         areatype,                    // r/o
         status  UPDATED,              // possibly updated (in ECMA)
         statid,                       // r/o
         lat, lon,                     // r/o
  FROM   index, hdr
  WHERE	 (obstype = $airep)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
