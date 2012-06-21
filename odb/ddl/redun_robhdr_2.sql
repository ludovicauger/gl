//
//-- ODB/SQL file 'redun_robhdr_2.sql'
//
//   Last updated:  07-Mar-2003
//

READONLY;

SET $tslot = -1;

CREATE VIEW redun_robhdr_2 AS
  SELECT seqno,                        // r/o; MUST BECOME FIRST
         abnob, mapomm,                       // r/o
         body.len,                     // r/o
  FROM   index, hdr
  WHERE	 ((obstype = $synop) OR (obstype = $dribu) OR (obstype = $temp )
     OR  (obstype = $paob ))
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
