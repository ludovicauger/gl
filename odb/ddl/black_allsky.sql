//
//-- ODB/SQL file 'black_allsky.sql'
//
//   Last updated:  02-Feb-2005
//

READONLY; // the view is entirely read/only

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_allsky AS
  SELECT scanpos@radiance, zenith, scanline@radiance, azimuth,  // r/o
     gen_centre,                    // r/o
     gen_subcentre,                 // r/o
     datastream                     // r/o
  FROM   timeslot_index, index, hdr, sat, radiance
  WHERE	 (obstype = $allsky)
    AND  (codetype = $ssmi)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND timeslot@timeslot_index > 0) OR (timeslot@timeslot_index == $tslot))
;
