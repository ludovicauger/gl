//
//-- ODB/SQL file 'camelo_robhdr.sql'
//
//   Last updated:  01-08-2000
//

CREATE VIEW camelo_robhdr AS
  SELECT seqno,
         body.len,
         obschar,
         obstype,
         sortbox,
         trlat,
         lat,
         lon
  FROM   index, hdr
;
