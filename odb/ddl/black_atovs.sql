//
//-- ODB/SQL file 'black_atovs.sql'
//
//   Last updated:  24-May-2000
//

READONLY; // the view is entirely read/only

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_atovs AS
  SELECT fov, zenith, scanline, bearing_azimuth      // r/o
  FROM   index, hdr, sat, atovs
  WHERE	 (obstype = $satem)
    AND  (codetype = $atovs)
//  AND  (obschar.codetype = $atovs)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
