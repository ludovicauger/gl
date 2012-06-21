//
//-- ODB/SQL file 'robhdr_gp_get_ssmi.sql'
//

READONLY; // .. except where  UPDATED qualifier was found

SET $tslot = -1;

CREATE VIEW robhdr_gp_get_ssmi AS
  SELECT seqno,                  // MDBONM (must be the first index; used to build MLNKH2B)
         lat,                    // MDBTLA
         lon,                    // MDBTLO
  FROM   timeslot_index, index, hdr
  WHERE  timeslot == $tslot AND  sensor == 6 AND codetype == 215 AND obstype == 7
;

