//
//-- ODB/SQL file 'duplchk_ps_1.sql'
//
//   Last updated:  18-May-2001
//

CREATE VIEW duplchk_ps_1 AS
  SELECT seqno, satid, sensor, date, time, msec, duplseqno[1]
    FROM hdr
   WHERE duplseqno[1] = 0
  SORTBY seqno
;
