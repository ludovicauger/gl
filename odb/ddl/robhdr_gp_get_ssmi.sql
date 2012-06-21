//
//-- ODB/SQL file 'robhdr_gp_get_ssmi.sql'
//

READONLY; // .. except where  UPDATED qualifier was found

SET $tslot = -1;
SET $kset = 0;

CREATE VIEW robhdr_gp_get_ssmi AS
  SELECT seqno,                  // MDBONM (must be the first index; used to build MLNKH2B)
         abnob,                  // MDB_ABNOB_AT_INDEX (do we need/use this at all ?)
         mapomm,                 // MDB_MAPOMM_AT_INDEX
  FROM   timeslot_index, index, hdr
  WHERE  timeslot == $tslot AND  kset = $kset
;

