//
//-- ODB/SQL file 'black_robhdr_4.sql'
//
//   Last updated:  02-Feb-2005
//

READONLY; // Except entries those marked with  UPDATED

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_robhdr_4 AS
  SELECT seqno,                         // r/o; MUST BECOME FIRST
         abnob, mapomm,                 // r/o
         body.len,                      // r/o
         obstype,                       // r/o
         codetype,                      // r/o
         instrument_type,               // r/o
         retrtype,                      // r/o
         areatype,                      // r/o
         date,                          // r/o
         time,                          // r/o
         report_status  UPDATED,        // possibly updated (in ECMA)
         report_blacklist  UPDATED,     // possibly updated (in ECMA)
         report_event2@hdr,             // r/o
         sensor,                        // r/o
         scanpos@radiance,              // r/o
         zenith@sat,                    // r/o
         solar_zenith@sat,              // r/o
         stalt,                         // r/o
         lat, lon,                      // r/o
         orography,                     // r/o
         statid,                        // r/o
         lsm UPDATED,                   // possibly updated
         snow_depth UPDATED,            // possibly updated
         t2m UPDATED,                   // possibly updated
         albedo UPDATED,                // possibly updated
         windspeed10m UPDATED,          // possibly updated
         reportype,
         satellite_identifier,          // readonly
         asr_pclear,                    // AMOUNT SEGMENT CLOUD FREE ASR GEOS
         asr_pcloudy,                   // CLOUD AMOUNT IN SEGMENT (LOW+MIDDLE+HIGH)
         asr_pcloudy_low,               // CLOUD AMOUNT IN SEGMENT LOW-CLOUDS
         asr_pcloudy_middle,            // CLOUD AMOUNT IN SEGMENT MIDLE-CLOUDS
         asr_pcloudy_high,              // CLOUD AMOUNT IN SEGMENT HIGH-CLOUDS
         source,                        // r/o
         scanpos@radiance, zenith, scanline@radiance, azimuth, cldcover,  // r/o
         gen_centre,                    // r/o
         gen_subcentre,                 // r/o
         datastream,                    // r/o
  FROM   timeslot_index, index, hdr, sat, radiance, modsurf
  WHERE (obstype = $satem)
    AND  (codetype = $atovs)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND timeslot@timeslot_index > 0) OR (timeslot@timeslot_index == $tslot))
;
