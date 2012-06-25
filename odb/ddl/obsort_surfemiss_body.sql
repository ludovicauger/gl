//
//-- ODB/SQL file 'obsort_surfemiss_body.sql'
//
//   Last updated:  20-Jul-2006
//

READONLY;

SET $all = 1;
SET $pe = 0;

CREATE VIEW obsort_surfemiss_body AS
  SELECT target, seqno, "*@surfemiss_body"
    FROM index, hdr, sat, radiance, surfemiss, surfemiss_body, body
   WHERE obstype = $satem
     AND (codetype = $ssmi OR codetype = $atovs)
     AND (   ($all = 1)
	  OR ($all = 0 AND report_status.active@hdr = 1 AND datum_status.active@body = 1)
	  OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)
     AND  surfemiss_body.len > 0
     AND  surfemiss_body.len == body.len
;
