//
//-- ODB/SQL file 'cantik_robody.sql'
//
//   Last updated:  01-11-2000
//

READONLY;

CREATE VIEW cantik_robody AS
  SELECT seqno,
         varno,
         rdbflag@body,
         anflag@body UPDATED,
         press
  FROM   index, hdr, body
;
