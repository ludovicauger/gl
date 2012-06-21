//
//-- ODB/SQL file 'obatabs_robhdr.sql'
//
//   Last updated:  07-Feb-2000
//

SET $tslot = -1;

CREATE VIEW obatabs_robhdr AS
  SELECT seqno, obstype, obschar,
	body.len,   // r/o (MLNK_hdr2body(2))
        lat, lon,   // r/o
        trlat, trlon                  // updated
    FROM index, hdr
   WHERE ($tslot == -1 AND tslot > 0) OR (tslot == $tslot)
;
