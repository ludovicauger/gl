//
//-- ODB/SQL file 'calico_robhdr.sql'
//
//   Last updated:  10-Oct-2001
//

READONLY;

CREATE VIEW calico_robhdr AS
  SELECT seqno,
         body.len,
         codetype,
         obstype,
         date,
  FROM   index, hdr
;
