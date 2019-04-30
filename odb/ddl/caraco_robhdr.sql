//
//-- ODB/SQL file 'caraco_robhdr.sql'
//
//   Last updated:  10-Oct-2001
//

READONLY;

CREATE VIEW caraco_robhdr AS
  SELECT seqno,
         obstype,
         sortbox UPDATED,
         trlat,
         lat,
         lon
  FROM   index, hdr
;
