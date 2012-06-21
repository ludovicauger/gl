//
//-- ODB/SQL file 'black_atovs.sql'
//
//   Last updated:  24-May-2000
//

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_atovs AS
  SELECT fov, zenith, scanline                   // r/o
  FROM   index, hdr, sat, atovs
  WHERE	 (obstype = $satem) AND (obschar.codetype = $atovs)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
