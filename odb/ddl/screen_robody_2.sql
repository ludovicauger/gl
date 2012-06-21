//
//-- ODB/SQL file 'screen_robody_2.sql'
//
//   Last updated:  19-Jan-2000
//


CREATE VIEW screen_robody_2 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         entryno,                      // r/o
	 rdbflag@body,
         status@body,                  // possibly updated (in ECMA)
         event1@body,                  // possibly updated (in ECMA)
         event2@body,                  // possibly updated (in ECMA)
         varno,                        // r/o
         press,                        // r/o
  FROM   index, hdr, body, errstat, update
;
