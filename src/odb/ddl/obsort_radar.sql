//
//-- ODB/SQL file 'obsort_radar.sql'
//
//   Last updated:  20-Jul-2006
//

READONLY;

SET $all = 1;
SET $pe = 0;

// Make sure the SQL applies only to rows where sat.len@hdr & radar.len@sat are > 0 :
SAFEGUARD;

CREATE VIEW obsort_radar AS
  SELECT target, seqno, "*@radar"
    FROM index, hdr, sat, radar
   WHERE obstype = $radar
     AND (   ($all = 1)
	  OR ($all = 0 AND report_status.active = 1)
	  OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)
;
