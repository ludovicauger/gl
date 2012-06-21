//
//-- ODB/SQL file 'black_satob.sql'
//
//   Last updated:  24-May-2000
//

SET $kset = 0;
SET $tslot = -1;
SET $obstype = 0;

CREATE VIEW black_satob AS
  SELECT comp_method,                  // r/o
	 QI[1:3]                       // r/o
  FROM   index, hdr, sat, satob
  WHERE	 (obstype = $satob)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
