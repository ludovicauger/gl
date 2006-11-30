//
//-- ODB/SQL file 'obsort_satob.sql'
//
//   Last updated:  18-May-2001
//

READONLY;

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_satob AS
  SELECT target, "*@satob"
    FROM index, hdr, sat, satob
   WHERE obstype = $satob
     AND (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)
;
