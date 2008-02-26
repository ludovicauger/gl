//
//-- ODB/SQL file 'robhdr_gp_get_ssmi.sql'
//

READONLY; // .. except where  UPDATED qualifier was found

SET $tslot = -1;

CREATE VIEW robhdr_gp_get_ssmi AS
  SELECT seqno,                  // MDBONM (must be the first index; used to build MLNKH2B)
         lat,                    // MDBTLA
         lon,                    // MDBTLO
         satid,                  // MDB_satid_AT_hdr
         scanpos@ssmi,           // MDBPNAS (field-of-view for ssmi)
         sensor@hdr,             // MDBSSIA (sensor ID number)
         zenith@ssmi,            // MDBZAN (satellite zenith  angle in degrees)
         azimuth@ssmi,           // MDBAZI (satellite azimuth angle in degrees)
  FROM   timeslot_index, index, hdr, sat, ssmi
  WHERE  timeslot == $tslot AND obstype == 7 AND codetype == 215 AND (sensor == 6 OR sensor == 10 OR sensor == 9 OR sensor == 17)
;

