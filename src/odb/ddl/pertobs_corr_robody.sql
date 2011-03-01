//
//-- ODB/SQL file 'pertobs_corr_robody.sql'
//
//   Last updated:  14-Oct-2004
//

UPDATED; // the default: all updated (except those with  READONLY or  READONLY)

SET $kset = 0;
SET $tslot = -1;
SET $codetype = 0;
SET $sensor = 0;    // NB: GETDB is called with group as the "sensor" argument

CREATE VIEW pertobs_corr_robody AS
  SELECT seqno  READONLY,              // r/o; MUST BE FIRST
         datum_status@body READONLY,         // r/o
         varno@body READONLY,          // r/o
         vertco_reference_1@body READONLY,          // r/o
         final_obs_error READONLY,     // r/o
         obsvalue,                     // updated
         hires@update[1],              // updated
         fg_depar@body,                // updated
  FROM   timeslot_index, index, hdr, body, errstat, update[1]
  WHERE	 (kset = $kset)
    AND  (($tslot == -1 AND timeslot@timeslot_index > 0) OR
(timeslot@timeslot_index == $tslot))
    AND  (obstype = $satob)
    AND  (codetype = $codetype)
    AND  (areatype = $sensor)  // NB: areatype holds the group number
;
