//
//-- ODB/SQL file 'sathdr_ozone.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;
// SET $kset = 0;
SET $obstype = 0;
SET $codetype = 0;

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
  FROM   index, hdr, sat, reo3
  WHERE	 obstype = $satem
    AND  codetype = $reo3
//  AND  obschar.codetype = $reo3
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
