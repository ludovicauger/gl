//
//-- ODB/SQL file 'black_robhdr_4.sql'
//
//   Last updated:  02-Feb-2005
//

READONLY; // Except entries those marked with  UPDATED

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_robhdr_4 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                // r/o
         body.len,                     // r/o
	     obstype,                  // r/o
         codetype,                     // r/o
         instrument_type,                     // r/o
         retrtype,                     // r/o
         areatype,                     // r/o
	     date,                     // r/o
	     time,                     // r/o
         report_status  UPDATED,              // possibly updated (in ECMA)
    	 report_blacklist  UPDATED,           // possibly updated (in ECMA)
         report_event2@hdr,                   // r/o
         sensor,                       // r/o
         scanpos@radiance,             // r/o
         zenith@sat,                   // r/o
         solar_zenith@sat,             // r/o
         stalt,                        // r/o
         lat, lon,                     // r/o
         orography,                       // r/o
         statid,                       // r/o
         lsm UPDATED,      // possibly updated
         predictor_3 UPDATED,      // possibly updated
         snow_depth UPDATED,      // possibly updated
         t2m UPDATED,      // possibly updated
         albedo UPDATED,      // possibly updated
         windspeed10m UPDATED,      // possibly updated

         predictor_5 UPDATED,      // possibly updated
         predictor_9 UPDATED,      // possibly updated
         predictor_10 UPDATED,      // possibly updated
         predictor_11 UPDATED,      // possibly updated
         predictor_12 UPDATED,      // possibly updated
         predictor_13 UPDATED,      // possibly updated
         predictor_14 UPDATED,      // possibly updated
         predictor_15 UPDATED,      // possibly updated
         predictor_16 UPDATED,      // possibly updated
  FROM   timeslot_index, index, hdr, sat, radiance, atovs, atovs_pred, modsurf
  WHERE	 (obstype = $satem)
    AND  (codetype = $atovs)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND timeslot@timeslot_index > 0) OR (timeslot@timeslot_index == $tslot))
;
