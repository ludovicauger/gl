//
//-- ODB/SQL file 'satem_robhdr_1.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;

CREATE VIEW satem_robhdr_1 AS
  SELECT seqno  READONLY,              // r/o; MUST BECOME FIRST
         body.len  READONLY,           // r/o
         obstype,                      // r/o
//       obschar,                      // possibly updated (in ECMA)
         codetype,                    // r/o
         insttype,              // r/o
         retrtype,               // r/o
         areatype,                    // r/o
         rdbflag,                      // r/o
         status,                       // possibly updated (in ECMA)
         event1,                       // possibly updated (in ECMA)
         event2,                       // possibly updated (in ECMA)
         date,                         // r/o
         time,                         // r/o
         lat, lon,                     // r/o
         statid,                       // r/o
         stalt,                        // r/o
  FROM   index, hdr
  WHERE	 obstype = $satem
    AND  ((codetype = $satem500)
     OR   (codetype = $satem250))
//  AND  ((obschar.codetype = $satem500)
//   OR   (obschar.codetype = $satem250))
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
