//
//-- ODB/SQL file 'screen_robody_3.sql'
//
//   Last updated:  17-May-2001
//

READONLY; // For printing statistics only

CREATE VIEW screen_robody_3 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
         status@body,                  // r/o
         event1@body,                  // r/o
         varno,                        // r/o
         fg_depar,                     // r/o
  FROM   index, hdr, body
;
