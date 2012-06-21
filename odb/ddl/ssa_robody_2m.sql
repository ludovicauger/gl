//
//-- ODB/SQL file 'ssa_robody_2m.sql'
//
//   Last updated:  04-Feb-2000
//

CREATE VIEW ssa_robody_2m AS // SSA-analysis (2m analyses); ROBODY-part
  SELECT seqno,              // r/o; Must become first
         varno,              // r/o
         status@body,        // r/o
         rdbflag@body,       // r/o
         obsvalue,           // r/o
    FROM hdr, body
   WHERE (obstype = $synop OR
          obstype = $dribu OR
          obstype = $temp)
;
