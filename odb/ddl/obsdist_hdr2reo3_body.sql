//
//-- ODB/SQL file 'obsdist_hdr2reo3_body.sql'
//
//   Created:  22-Jun-2009
//

READONLY;

SET $pe = 0;
SET $obstype = -1;
SET $codetype = -1;
SET $sensor = -1;

NOREORDER; // Do not change the given table order in FROM-statement (important)

CREATE VIEW obsdist_hdr2reo3_body AS
  SELECT distribid, seqno
    FROM hdr, sat, reo3, body, reo3_body
       WHERE 1 <= distribid
       AND distribtype = 1

// the following are always true and needed in order to make sure that:

// (a) search order is preserved as in obsdist_hdr2body [-> NOREORDER]
// (b) tables "sat, reo3, reo3_body"  won't get ignored

     AND (#reo3_body >= 1)

// (c) query doesn't return anything, when reo3_body is in fact empty
//      (this is needed only during the transition period when ALIGNment
//       between body & reo3_body may not be established/true)

     AND (reo3_body.len@reo3 > 0)

// (d) data is *REALLY* reo3-related (see obsdist_reo3.sql)

     AND (obstype = $satem) AND (codetype = $reo3)
       AND (obstype = $obstype OR $obstype = -1 )
       AND (codetype = $codetype OR $codetype = -1)
     AND (sensor = $sensor OR $sensor = -1)
     AND paral($pe, distribid)
;
