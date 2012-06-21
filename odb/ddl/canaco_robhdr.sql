//
//-- ODB/SQL file 'canaco_robhdr.sql'
//
//   Last updated:  01-11-2000
//

CREATE VIEW canaco_robhdr AS
  SELECT  seqno,
          body.len,
          obstype,
          sortbox,
          obschar,
          lon,
          lat,
          trlat
  FROM    index, hdr
  ORDERBY obstype, sortbox
;
