//
//-- ODB/SQL file 'satpred_level1cgeos.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;
// SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

CREATE VIEW satpred_level1cgeos AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
         predictor[1:16],         // r/o
  FROM   index, hdr, sat, atovs, atovs_pred
  WHERE	 obstype = $satem
    AND  codetype = $rad1c
//  AND  obschar.codetype = $rad1c
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
