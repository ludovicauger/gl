//
//-- ODB/SQL file 'black_robhdr_6.sql'
//
//   Last updated:  02-Feb-2005
//

READONLY; // Except entries those marked with  UPDATED

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_robhdr_6 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                // r/o
         body.len,                     // r/o
         obstype,                      // r/o
         codetype,                     // r/o
         instrument_type,              // r/o
         retrtype,                     // r/o
         areatype,                     // r/o
         date,                         // r/o
         time,                         // r/o
         report_status  UPDATED,              // possibly updated (in ECMA)
         report_blacklist  UPDATED,           // possibly updated (in ECMA)
         sensor,                       // r/o
         stalt,                        // r/o
         lat, lon,                     // r/o
         orography,                    // r/o
         statid,                       // r/o
         reportype,
         satellite_identifier,         // r/o
         source,                       // r/o
         scanpos@radiance, zenith, scanline@radiance, azimuth,  // r/o
         gen_centre,                    // r/o
         gen_subcentre,                 // r/o
         datastream                     // r/o
  FROM   timeslot_index, index, hdr, modsurf, sat, radiance
  WHERE ((obstype = $allsky) AND (codetype = $ssmi))
    AND  (kset = $kset)
    AND  (($tslot == -1 AND timeslot@timeslot_index > 0) OR (timeslot@timeslot_index == $tslot))
;
