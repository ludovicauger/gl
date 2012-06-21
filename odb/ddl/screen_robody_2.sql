//
//-- ODB/SQL file 'screen_robody_2.sql'
//
//   Last updated:  17-May-2001
//

READONLY;

CREATE VIEW screen_robody_2 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
	 rdbflag@body,
         status@body  UPDATED,                  // possibly updated (in ECMA)
         event1@body  UPDATED,                  // possibly updated (in ECMA)
         event2@body  UPDATED,                  // possibly updated (in ECMA)
         varno,                        // r/o
         press,                        // r/o
  FROM   index, hdr, body
;
