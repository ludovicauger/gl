//
//-- ODB/SQL file 'caredo_robhdr.sql'
//
//   Last updated:  10-Aug-2009
//

READONLY;

CREATE VIEW caredo_robhdr AS
  SELECT seqno,
         body.len,
         obstype,
         date,
         time,
         statid,
         lat,
         lon
  FROM   index, hdr
;
