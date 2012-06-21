//
//-- ODB/SQL file 'getsatobid.sql'
//
//   Last updated:  21-Jun-2002
//

READONLY;

CREATE VIEW getsatobid AS
     SELECT satid@sat, obschar, comp_method
   UNIQUEBY satid@sat, obschar.codetype, comp_method
       FROM hdr, sat, satob
      WHERE obstype = $satob
    ORDERBY satid@sat, obschar, comp_method
;
