//
//-- ODB/SQL file 'cavodk_robhdr.sql'
//
//   Last updated:  01-12-2000
//

CREATE VIEW cavodk_robhdr AS
  SELECT  seqno,
          body.len,
          obstype,
          lon,
          lat,
          trlat
  FROM    index, hdr
;
