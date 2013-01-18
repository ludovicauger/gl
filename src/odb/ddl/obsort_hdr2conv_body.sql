//
//-- ODB/SQL file 'obsort_hdr2conv_body.sql'
//
//   Last updated:  22-Mar-2011
//

READONLY;

SET $all = 1;
SET $pe = 0;

NOREORDER; // Do not change the given table order in FROM-statement (important)

CREATE VIEW obsort_hdr2conv_body AS
  SELECT target, seqno
    FROM index, hdr, conv, body, conv_body
   WHERE (   ($all = 1)
          OR ($all = 0 AND report_status.active@hdr = 1 AND datum_status.active@body = 1)
          OR ($all = 2 ) )
     AND obstype IN (1,2,4,5,6) // groupid = 17
     AND (#conv_body >= 1)
     AND (conv_body.len@conv > 0)
     AND paral($pe, target)
;
