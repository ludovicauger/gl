//
//-- ODB/SQL file 'getairepid.sql'
//
//   Last updated:  30-Jun-2005

//

READONLY;

CREATE VIEW getairepid AS
     SELECT DISTINCT statid@hdr, codetype
      FROM hdr, conv, body
      WHERE obstype==$airep and codetype IN (144, 145, 148, 149) and
            varno==$t and obsvalue IS NOT NULL
      ORDERBY codetype, statid@hdr
;

