//
//-- ODB/SQL file 'fetchbufr.sql'
//
//   Last updated:  19-Jan-2000
//

SET $seqno_min = 0;
SET $seqno_max = -1;
SET $obstype = -1;
SET $codetype = -1;
SET $rdbtype = -1;
SET $subtype = -1;
SET $bufrtype = -1;

CREATE VIEW fetchbufr AS
    SELECT msg
  UNIQUEBY seqno
      FROM hdr, bufr
     WHERE
	($seqno_max >= seqno >= $seqno_min)
		OR
	(obstype = $obstype)
       AND
     (codetype = $codetype)
//   (obschar.codetype = $codetype)
		OR
	(rdbtype = $rdbtype AND subtype = $subtype AND bufrtype = $bufrtype)
;
