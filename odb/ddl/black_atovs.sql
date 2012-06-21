//
//-- ODB/SQL file 'black_atovs.sql'
//
//   Last updated:  02-Feb-2005
//

READONLY; // the view is entirely read/only

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_atovs AS
  SELECT fov, zenith, scanline, bearing_azimuth, cldcover,      // r/o
     gen_centre,                    // r/o
     gen_subcentre,                 // r/o
     datastream                     // r/o
  FROM   timeslot_index, index, hdr, sat, atovs
  WHERE	 (obstype = $satem)
    AND  (codetype = $atovs)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
