//
//-- ODB/SQL file 'sat_rtovs.sql'
//
//   Last updated:  07-Nov-2002
//

READONLY; // Fully a read/only view

SET $tslot = -1;
SET $kset = 0;

CREATE VIEW sat_rtovs AS
  SELECT seqno,                   // r/o; MUST BECOME FIRST
         skintemp[$ADJ],          // r/o
         mwave_surfemiss[$ADJ],   // r/o
         loc_counter,             // r/o
    FROM timeslot_index, index, hdr, sat, rtovs, rtovs_slev
   WHERE (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
     AND kset = $kset
     AND obstype = $satem 
     AND (obschar.codetype = $rtovs OR obschar.codetype = $tovs)
;
