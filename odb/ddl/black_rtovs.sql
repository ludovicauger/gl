//
//-- ODB/SQL file 'black_rtovs.sql'
//
//   Last updated:  17-May-2001
//

READONLY; // the view is entirely read/only

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_rtovs AS
  SELECT dataproc ,                     // r/o
	 landsea ,
	 skintemp_1 
  FROM   index, hdr, sat, rtovs, rtovs_slev
  WHERE	 (obstype = $satem) 
    AND ((obschar.codetype = $rtovs) OR (obschar.codetype = $tovs))
    AND  (kset = $kset)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
