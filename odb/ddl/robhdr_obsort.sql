//
//-- ODB/SQL file 'robhdr_obsort.sql'
//
//   Last updated:  19-Jan-2000
//

SET $all = 1;
SET $pe = 0;

CREATE VIEW robhdr_obsort AS
  SELECT lat, lon                //  r/o
    FROM index, hdr
   WHERE (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND subtype@hdr = 1) )
;
