//
//-- ODB/SQL file 'robhdr_mwave_get_ssmi.sql'
//

READONLY; // .. except where  UPDATED qualifier was found

SET $hdr_min = 999;
SET $hdr_max = 0;

CREATE VIEW robhdr_mwave_get_ssmi AS
  SELECT seqno,                         // MDBONM (must be the first index; used to build MLNKH2B)
         mapomm,                        // MDB_MAPOMM_AT_INDEX
         gp_number,                     // MDB_GP_NUMBER hdr
         report_status@hdr,
         satellite_identifier@sat,                     // MDB_satid_AT_hdr
         sensor@hdr,                    // MDBSSIA
         zenith,                   // MDB_ZENITH_AT_SAT (satellite zenith  angle in degrees)
         azimuth,                  // MDB_AZIMUTH_AT_SAT 
         ob_p19,                   // MDB_OB_P19
         ob_p37,                   // MDB_OB_P37
         scanpos@radiance,         
         time,lat,lon,  
  FROM   timeslot_index, index, hdr, sat, allsky, radiance
  WHERE  (timeslot@timeslot_index BETWEEN $hdr_min AND $hdr_max) AND codetype == 215 AND obstype == 7 
  ORDERBY seqno
;

