//
//-- ODB/SQL file 'mkglobstab.sql'
//
//   Last updated:  19-Jan-2000
//

SET $tslot = -1;
SET $obstype = 0;

CREATE VIEW mkglobstab AS
  SELECT seqno, 
         obstype, obschar, 
         lat, lon, trlat, trlon, statid
    FROM index, hdr
//   WHERE tslot > 0
;
