//
//-- ODB/SQL file 'obsort_hdr2reo3_body.sql'
//
//   Last updated:  20-Jul-2006
//

READONLY;

SET $all = 1;
SET $pe = 0;

NOREORDER; // Do not change the given table order in FROM-statement (important)

CREATE VIEW obsort_hdr2reo3_body AS
  SELECT target, seqno
    FROM index, hdr, sat, reo3, body, reo3_body
   WHERE (   ($all = 1)
          OR ($all = 0 AND report_status.active@hdr = 1 AND datum_status.active@body = 1)
          OR ($all = 2 AND zone@hdr = 1) )
     AND  paral($pe, target)

// the following are always true and needed in order to make sure that:

// (a) search order is preserved as in obsort_hdr2body [-> NOREORDER]
// (b) tables "sat, reo3, reo3_body"  won't get ignored

     AND (#reo3_body >= 1)

// (c) query doesn't return anything, when reo3_body is in fact empty
//      (this is needed only during the transition period when ALIGNment
//       between body & reo3_body may not be established/true)

     AND (reo3_body.len@reo3 > 0)

// (d) data is *REALLY* reo3-related (see obsort_reo3.sql)

     AND (obstype = $satem) AND (codetype = $reo3)
;
