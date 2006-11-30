//
//-- ODB/SQL file 'obsort_limb.sql'
//
//   Last updated:  23-Nov-2004
//

READONLY;

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_limb AS
  SELECT target, "*@limb"
    FROM index, hdr, sat, limb
   WHERE obstype = $limb
     AND (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)
;
