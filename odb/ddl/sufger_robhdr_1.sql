//
//-- ODB/SQL file 'sufger_robhdr_1.sql'
//
//   Last updated:  17-May-2001
//

READONLY;

SET $tslot = -1;

CREATE VIEW sufger_robhdr_1 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                       // r/o
         body.len,                     // r/o
         obstype,                      // r/o
//       obschar,                      // r/o
         codetype,                    // r/o
         insttype,              // r/o
         retrtype,               // r/o
         areatype,                    // r/o
	     sensor,                       // r/o
         lat, lon,                     // r/o
  FROM   index, hdr
  WHERE	 (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
