//
//-- ODB/SQL file 'obsort_aeolus_hdr.sql'
//
//   Last updated:  20-Jul-2006
//

READONLY;

SET $all = 1;
SET $pe = 0;

// Make sure the SQL applies only to rows where sat.len@hdr & aeolus_hdr.len@sat are > 0 :
SAFEGUARD;

CREATE VIEW obsort_aeolus_hdr AS
  SELECT target, seqno, "*@aeolus_hdr"
    FROM index, hdr, sat, aeolus_hdr
   WHERE obstype = $lidar
     AND codetype = $aeolus
     AND (   ($all = 1)
	  OR ($all = 0 AND report_status.active = 1) )
     AND  paral($pe, target)
;
