//
//-- ODB/SQL file 'sathdr_ozone.sql'
//
//   Last updated:  02-Feb-2005
//

SET $tslot = -1;

CREATE VIEW sathdr_ozone AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
         satid,                   // r/o
         instrument_type@reo3,    // r/o
         product_type,            // r/o
         fov,                     // r/o
         quality_retrieval,       // r/o
         number_layers,           // r/o
         lat_fovcorner[1:4],      // r/o
         lon_fovcorner[1:4],      // r/o
         solar_elevation,         // r/o
         cloud_cover,             // r/o
         cloud_top_press,         // r/o
  FROM   timeslot_index, index, hdr, sat, reo3
  WHERE	 obstype = $satem
    AND  codetype = $reo3
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
;
