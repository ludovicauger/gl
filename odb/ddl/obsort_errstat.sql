//
//-- ODB/SQL file 'obsort_errstat.sql'
//
//   Last updated:  19-Jan-2000
//

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_errstat AS
  SELECT target, "*@errstat"
    FROM index, hdr, errstat, body
   WHERE ($all = 1 OR status.active@hdr = 1)
     AND ($all = 1 OR status.active@body = 1)
     AND  paral($pe, target)
;
