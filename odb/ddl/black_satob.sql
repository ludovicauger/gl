//
//-- ODB/SQL file 'black_satob.sql'
//
//   Last updated:  17-May-2001
//

READONLY; // the view is entirely read/only

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_satob AS
  SELECT comp_method,                  // r/o
	 QI[1:3],                      // r/o
         zenith                        // r/o
  FROM   index, hdr, sat, satob
  WHERE	 (obstype = $satob)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
