//
//-- ODB/SQL file 'canaco_robhdr.sql'
//
//   Last updated:  10-Oct-2001
//

READONLY;

CREATE VIEW canaco_robhdr AS
  SELECT  seqno,
          body.len,
          obstype,
          sortbox,
          insttype,
          lon,
          lat,
          trlat
  FROM    index, hdr
  ORDERBY obstype, sortbox
;
