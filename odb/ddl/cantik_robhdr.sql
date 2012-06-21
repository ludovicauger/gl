//
//-- ODB/SQL file 'cantik_robhdr.sql'
//
//   Last updated:  01-11-2000
//

CREATE VIEW cantik_robhdr AS
  SELECT seqno,
         body.len,
         obstype,
         trlat
  FROM   index, hdr
;
