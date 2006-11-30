//
//-- ODB/SQL file 'robhdr_obsort.sql'
//
//   Last updated:  17-May-2001
//

READONLY; // the view is treated as read/only

SET $all = 1;

CREATE VIEW robhdr_obsort AS
  SELECT lat, lon                //  r/o
    FROM index, hdr
   WHERE (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND zone@hdr = 1) )
;
