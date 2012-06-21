//
//-- ODB/SQL file 'duplchk_ps_1.sql'
//
//   Last updated:  19-Jan-2000
//

SET $pe = -1;

CREATE VIEW duplchk_ps_1 AS
  SELECT seqno, satid, sensor, date, time, msec, duplseqno[1]
    FROM hdr
   WHERE duplseqno[1] = 0
  SORTBY seqno
;
