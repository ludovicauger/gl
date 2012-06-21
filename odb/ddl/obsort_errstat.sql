//
//-- ODB/SQL file 'obsort_errstat.sql'
//
//   Last updated:  18-May-2001
//


READONLY;

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_errstat AS
  SELECT target, "*@errstat"
    FROM index, hdr, errstat, body
   WHERE (   ($all = 1)
	  OR ($all = 0 AND status.active@hdr = 1 AND status.active@body = 1)
	  OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)
;
