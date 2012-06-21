//
//-- ODB/SQL file 'robhdr.sql'
//
//   Last updated:  19-Jan-2000
//

SET $kset = 0;
SET $obstype = 0;

CREATE VIEW robhdr AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob,                        // r/o
         sensor,
         body.len,                     // r/o
	 obstype, obschar,             // r/o
	 date, time,                   // r/o
         instspec,                     // r/o
         stalt,                        // possibly updated (in ECMA)
         anemoht,                      // r/o
//       baroht,                       // not yet used (r/o)
         lat, lon,                     // r/o
  FROM   index, hdr
  WHERE	 kset = $kset
;
