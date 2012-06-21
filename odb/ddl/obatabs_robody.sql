//
//-- ODB/SQL file 'obatabs_robody.sql'
//
//   Last updated:  07-Feb-2000
//

SET $tslot = -1;

CREATE VIEW obatabs_robody AS
  SELECT entryno  // updated
    FROM index, hdr, body
   WHERE ($tslot == -1 AND tslot > 0) OR (tslot == $tslot)
;
