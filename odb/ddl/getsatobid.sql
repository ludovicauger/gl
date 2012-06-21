//
//-- ODB/SQL file 'getsatobid.sql'
//
//   Last updated:  17-Nov-2000
//

CREATE VIEW getsatobid AS
     SELECT satid@sat, obschar, comp_method
   UNIQUEBY satid@sat, obschar.codetype, comp_method
       FROM index, hdr, sat, satob
      WHERE obstype = $satob
    ORDERBY satid@sat, obschar, comp_method

;
