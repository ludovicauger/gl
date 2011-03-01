//
//-- ODB/SQL file 'obsort_hdr2surfemiss_body.sql'
//
//   Last updated:  18-May-2001
//

READONLY;

SET $all = 1;
SET $pe = 0;

NOREORDER; // Do not change the given table order in FROM-statement (important)

CREATE VIEW obsort_hdr2surfemiss_body AS
  SELECT target, seqno
    FROM index, hdr, sat, radiance, surfemiss, body, surfemiss_body
   WHERE (   ($all = 1)
	  OR ($all = 0 AND report_status.active@hdr = 1 AND datum_status.active@body = 1)
	  OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)
     AND (#surfemiss_body >= 1)
     AND (surfemiss_body.len@surfemiss > 0)
     AND ((obstype = $satem) AND (codetype = $ssmi OR codetype = $atovs))
;
