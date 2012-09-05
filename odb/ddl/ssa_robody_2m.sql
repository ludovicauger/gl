//
//-- ODB/SQL file 'ssa_robody_2m.sql'
//
//   Last updated:  17-May-2002
//


READONLY;

CREATE VIEW ssa_robody_2m AS // SSA-analysis (2m analyses); ROBODY-part
  SELECT seqno,                      // r/o; Must become first
         varno,                      // r/o
         datum_rdbflag@body UPDATED,       // r/o
         datum_status@body UPDATED,        // possibly updated
         datum_anflag@body UPDATED,        // possibly updated
         datum_event1@body UPDATED,        // possibly updated
         datum_event2@body UPDATED,        // possibly updated
         obsvalue UPDATED,           // possibly updated
         fg_depar  UPDATED,          // possibly updated
         an_depar  UPDATED,          // possibly updated
         level@conv_body,                 // r/o
    FROM hdr, body, conv, conv_body
   WHERE  (reportype >= 16001 AND reportype <= 16009 ) 
      OR ( (reportype == 16019 OR reportype == 16020 OR reportype == 16022 OR reportype == 16023 OR reportype == 16024) 
           AND ( varno  == 2 OR varno == 39 OR varno == 59 OR varno == 40
            OR varno == 29 OR varno == 58 )) 
;
