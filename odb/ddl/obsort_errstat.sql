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
   WHERE (   ($all = 1)
	  OR ($all = 0 AND status.active@hdr = 1 AND status.active@body = 1)
	  OR ($all = 2 AND subtype@hdr = 1) )
     AND  paral($pe, target)
;
