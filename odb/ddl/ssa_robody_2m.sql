//
//-- ODB/SQL file 'ssa_robody_2m.sql'
//
//   Last updated:  17-May-2002
//


READONLY;

CREATE VIEW ssa_robody_2m AS // SSA-analysis (2m analyses); ROBODY-part
  SELECT seqno,                      // r/o; Must become first
         varno,                      // r/o
         rdbflag@body UPDATED,       // r/o
         status@body UPDATED,        // possibly updated
         anflag@body UPDATED,        // possibly updated
         event1@body UPDATED,        // possibly updated
         event2@body UPDATED,        // possibly updated
         obsvalue UPDATED,           // possibly updated
         fg_depar  UPDATED,          // possibly updated
         an_depar  UPDATED,          // possibly updated
         level@body,                 // r/o
    FROM hdr, body
   WHERE (obstype = $synop OR
          obstype = $dribu OR
          obstype = $temp)
;
