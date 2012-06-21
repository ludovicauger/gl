//
//-- ODB/SQL file 'screen_robody_3.sql'
//
//   Last updated:  19-Jan-2000
//


CREATE VIEW screen_robody_3 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body,                  // possibly updated (in ECMA)
         event1@body,                  // possibly updated (in ECMA)
         varno,                        // r/o
         fg_depar,                     // possibly updated (in ECMA)
  FROM   index, hdr, body, errstat, update
;
