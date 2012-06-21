//
//-- ODB/SQL file 'cancer_robhdr.sql'
//
//   Last updated:  01-08-2000
//

CREATE VIEW cancer_robhdr AS
  SELECT seqno,
         body.len,
         obstype,
         obschar,
         lat,
         trlat,
         stalt
  FROM   index, hdr
;
