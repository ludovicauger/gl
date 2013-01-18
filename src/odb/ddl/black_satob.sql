//
//-- ODB/SQL file 'black_satob.sql'
//
//   Last updated:  02-Feb-2005
//

READONLY; // the view is entirely read/only

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_satob AS
  SELECT comp_method,                  // r/o
	 QI_FC,                         // r/o
     QI_NOFC,                       // r/o
     RFF,                           // r/o
     zenith,                        // r/o
     gen_centre,                    // r/o
     gen_subcentre,                 // r/o
     datastream                     // r/o
  FROM   timeslot_index, index, hdr, sat, satob
  WHERE	 (obstype = $satob)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND timeslot@timeslot_index > 0) OR (timeslot@timeslot_index == $tslot))
;
