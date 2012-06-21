//
//-- ODB/SQL file 'obsort_hdr2atovs_body.sql'

READONLY;

SET $all = 1;
SET $pe = 0;

NOREORDER; // Do not change the given table order in FROM-statement (important)

CREATE VIEW obsort_hdr2atovs_body AS
  SELECT target, seqno
   FROM index, hdr, sat, atovs, body, atovs_body
   WHERE (   ($all = 1)
          OR ($all = 0 AND status.active@hdr = 1 AND status.active@body = 1)
          OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)
     AND (#atovs_body >= 1)
     AND (atovs_body.len@atovs > 0)
     AND (obstype = $atovs)
;
