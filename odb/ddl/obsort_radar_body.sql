//
//-- ODB/SQL file 'obsort_radar_body.sql'
//
//   Last updated:  21-Dec-2005
//

READONLY;

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_radar_body AS
  SELECT target, "*@radar_body"
    FROM index, hdr, sat, radar, radar_body, body
   WHERE obstype = $radar
     AND (   ($all = 1)
	  OR ($all = 0 AND status.active@body = 1)
	  OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)
;
