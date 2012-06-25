//
//-- ODB/SQL file 'decis_robhdr_2.sql'
//
//   Last updated:  02-Feb-2005
//

READONLY; // .. except those marked with  UPDATED

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW decis_robhdr_2 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                // r/o
         body.len,                     // r/o
         obstype,                      // r/o
         codetype,                     // r/o
         insttype,                     // r/o
         retrtype,                     // r/o
         areatype,                     // r/o
	     date,                     // r/o
	     time,                     // r/o
         event1  UPDATED,              // possibly updated (in ECMA)
         status  UPDATED,              // possibly updated (in ECMA)
         rdbflag,                      // r/o
         sensor,                       // r/o
         stalt  UPDATED,               // possibly updated (in ECMA)
         lat, lon,                     // r/o
         modoro  UPDATED,              // possibly updated (in ECMA)
         modlsm  UPDATED,              // possibly updated (in ECMA)
         statid,                       // r/o
  FROM   timeslot_index, index, hdr
  WHERE	 (kset = $kset)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
