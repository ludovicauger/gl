//
//-- ODB/SQL file 'ssa_robody_snow.sql'
//
//   Last updated:  04-Feb-2000
//

CREATE VIEW ssa_robody_snow AS // SSA-analysis (snow only); ROBODY-part
  SELECT seqno,              // r/o; Must become first
         varno,              // r/o
         status@body,        // r/o
         rdbflag@body,       // r/o
         obsvalue,           // r/o
    FROM hdr, body
   WHERE obstype = $synop
;
