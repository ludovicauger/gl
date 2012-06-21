//
//-- ODB/SQL file 'black_robhdr_7.sql'
//
//   Last updated:  17-May-2001
//   A. Dethof 15/8/2001: add cloud top pressure
//

READONLY; // Except entries those marked with  UPDATED

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_robhdr_7 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                       // r/o
         body.len,                     // r/o
	     obstype,                      // r/o
//       obschar,                      // r/o
         codetype,                    // r/o
         insttype@hdr,          // r/o
         retrtype,               // r/o
         areatype,                    // r/o
	     date,                         // r/o
	     time,                         // r/o
         status  UPDATED,              // possibly updated (in ECMA)
         blacklist  UPDATED,           // possibly updated (in ECMA)
         instrument_type@reo3,         // r/o
         product_type,                 // r/o
         fov,                          // r/o
         quality_retrieval,            // r/o
         solar_elevation,              // r/o
         cloud_cover,                  // r/o
         cloud_top_press,              // r/o
         stalt,                        // r/o
         lat, lon,                     // r/o
         modoro,                       // r/o
         statid,                       // r/o
  FROM   index, hdr, sat, reo3
  WHERE	 (obstype = $satem)
    AND  (codetype = $reo3)
//  AND  (obschar.codetype = $reo3)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
