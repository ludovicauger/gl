//
//-- ODB/SQL file 'obsort_ddrs.sql'
//
//   Last updated:  19-Jan-2000
//

SET $pe = 0;

CREATE VIEW obsort_ddrs AS
     SELECT bulkdata            // r/o
       FROM ddrs
;
