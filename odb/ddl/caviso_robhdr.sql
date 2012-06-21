//
//-- ODB/SQL file 'caviso_robhdr.sql'
//
//   Last updated:  01-08-2000
//

CREATE VIEW caviso_robhdr AS
  SELECT seqno,
         body.len,
         obschar,
         obstype,
         sortbox,
         date,
         time,
         statid,
         trlat,
         lat,
         lon,
         stalt
  FROM   index, hdr
;
