//
//-- ODB/SQL file 'obsort_reo3.sql'
//
//   Last updated:  20-Jul-2006
//

READONLY;

SET $all = 1;
SET $pe = 0;

// Make sure the SQL applies only to rows where sat.len@hdr & reo3.len@sat are > 0 :
SAFEGUARD;

CREATE VIEW obsort_reo3 AS
  SELECT target, seqno, "*@reo3"
    FROM index, hdr, sat, reo3
   WHERE obstype = $satem
     AND (codetype = $reo3)
     AND (   ($all = 1)
	  OR ($all = 0 AND report_status.active = 1)
	  OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)
;
