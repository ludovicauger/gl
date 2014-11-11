//
//-- ODB/SQL file 'black_robhdr_7.sql'
//
//   Last updated:  02-Feb-2005
//   A. Dethof 15/8/2001: add cloud top pressure
//

READONLY; // Except entries those marked with  UPDATED

SET $kset = 0;
SET $tslot = -1;

CREATE VIEW black_robhdr_7 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                // r/o
         body.len,                     // r/o
	     obstype,                      // r/o
         codetype,                     // r/o
         instrument_type@hdr,                 // r/o
         retrsource,                   // r/o
         retrtype,                     // r/o
         areatype,                     // r/o
	     date,                         // r/o
	     time,                         // r/o
         report_status  UPDATED,              // possibly updated (in ECMA)
         report_blacklist  UPDATED,           // possibly updated (in ECMA)
         instrument_type@resat,         // r/o
         product_type,                 // r/o
         scanpos@resat,                 // r/o
         quality_retrieval,            // r/o
         solar_elevation,              // r/o
         cloud_cover,                  // r/o
         cloud_top_press,              // r/o
         surface_type_indicator,       // r/o
         stalt,                        // r/o
         lat, lon,                     // r/o
         orography,                       // r/o
         statid,                       // r/o
         reportype,
         satellite_identifier,         // r/o
         source,                       // r/o
  FROM   timeslot_index, index, hdr, sat, resat, modsurf
  WHERE	 (obstype = $satem)
    AND  (codetype = $resat)
    AND  (kset = $kset)
    AND  (($tslot == -1 AND timeslot@timeslot_index > 0) OR (timeslot@timeslot_index == $tslot))
;
