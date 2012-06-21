//
//-- ODB/SQL file 'duplchk_ps_2.sql'
//
//   Last updated:  19-Jan-2000
//

SET $pe = -1;

CREATE VIEW duplchk_ps_2 AS
  SELECT seqno, satid, sensor, lat, lon, duplseqno[1]
    FROM hdr
   WHERE duplseqno[1] = 0
  SORTBY seqno
;
