//
//-- ODB/SQL file 'obsort_reo3_body.sql'
//
//   Last updated:  20-Jul-2006
//

READONLY;

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_reo3_body AS
  SELECT target, seqno, "*@reo3_body"
    FROM index, hdr, sat, reo3, reo3_body, body
   WHERE obstype = $satem
     AND (codetype = $reo3)
     AND (   ($all = 1)
	  OR ($all = 0 AND report_status.active@hdr = 1 AND datum_status.active@body = 1)
	  OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)
     AND  reo3_body.len > 0
     AND  reo3_body.len == body.len
;
