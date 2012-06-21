//
//-- ODB/SQL file 'xcheck.sql'
//
//   Last updated:  19-Jan-2000
//


CREATE VIEW xcheck AS
     SELECT andate, antime, hdr.len, source, version
       FROM desc
    SORT BY andate, antime
;
