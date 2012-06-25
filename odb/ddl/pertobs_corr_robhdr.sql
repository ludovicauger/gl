//
//-- ODB/SQL file 'pertobs_corr_robhdr.sql'
//
//   Last updated:  14-Oct-2004
//

READONLY; // All read/only except selected columns marked with  UPDATED

SET $kset = 0;
SET $tslot = -1;
SET $codetype = 0;
SET $sensor = 0;    // NB: GETDB is called with group as the "sensor" argument

CREATE VIEW pertobs_corr_robhdr AS
  SELECT seqno,               // r/o; MUST BE FIRST
         body.len,            // r/o
         report_status,              // r/o
         obstype,             // r/o
         lat,                 // r/o
         lon,                 // r/o
  FROM   timeslot_index, index, hdr
  WHERE	 (kset = $kset)
    AND  (($tslot == -1 AND timeslot@timeslot_index > 0) OR
(timeslot@timeslot_index == $tslot))
    AND  (obstype = $satob)
    AND  (codetype = $codetype)
    AND  (areatype = $sensor)    // NB: areatype holds the group number
;
