//
//-- ODB/SQL file 'hop_canari_robhdr.sql'
//
//   Last updated:  01-08-2000
//

SET $kset = 0;

CREATE VIEW hop_canari_robhdr AS
  SELECT seqno,
         body.len,
         abnob,
         obschar,
         lat,
         stalt,
         anemoht,
         baroht
  FROM   index, hdr
  WHERE  kset = $kset
;
