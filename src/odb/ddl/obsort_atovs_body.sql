//
//-- ODB/SQL file 'obsort_atovs_body.sql'
//
//   Last updated:  20-Jul-2006
//

READONLY;

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_atovs_body AS
  SELECT target, seqno, "*@atovs_body"
    FROM index, hdr, sat, atovs, atovs_body, body
   WHERE obstype = $satem AND codetype=$atovs
     AND (   ($all = 1)
	  OR ($all = 0 AND status.active@body = 1)
	  OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)
     AND  atovs_body.len > 0
     AND  atovs_body.len == body.len
;
