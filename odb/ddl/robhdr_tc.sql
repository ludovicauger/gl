//
//-- ODB/SQL file 'robhdr_tc.sql'
//
//   Last updated:  19-Jan-2000
//

SET $obstype = 0;

CREATE VIEW robhdr_tc AS     // Time correlation; ROBHDR-part
  SELECT seqno,              // r/o; Must become first
         body.len,           // r/o
         date, time,         // r/o
         obstype, obschar,   // r/o
         abnob,              // r/o
         lat, lon, statid,   // r/o
    FROM index, hdr
   WHERE obstype = $synop
      OR obstype = $dribu
;
