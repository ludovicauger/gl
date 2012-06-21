//
//-- ODB/SQL file 'getsatobid.sql'
//
//   Last updated:  21-Jun-2002
//

READONLY;

CREATE VIEW getsatobid AS
     SELECT DISTINCT satid@sat, codetype, comp_method
       FROM hdr, sat, satob
      WHERE obstype = $satob
    ORDERBY satid@sat, codetype,   comp_method
;
