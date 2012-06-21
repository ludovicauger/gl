//
//-- ODB/SQL file 'thinn_robhdr_7.sql'
//
//   Last updated:  01-Feb-2000
//

READONLY;

SET $tslot = -1;

CREATE VIEW thinn_robhdr_7 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         body.len,                     // r/o
	     date,                         // r/o
	     time,                         // r/o
         obschar,                      // r/o
         obstype,                      // r/o
         status UPDATED,                       // possibly updated (in ECMA)
         event1 UPDATED,                       // possibly updated (in ECMA)
	 lat, lon
  FROM   index, hdr
  WHERE	 (obstype = $satem)
    AND  (obschar.codetype = $satem500)
    AND  (tslot = $tslot)
//  AND  (status.active = 1) AND (tslot = $tslot)
;
