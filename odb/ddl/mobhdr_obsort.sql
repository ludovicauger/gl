//
//-- ODB/SQL file 'mobhdr_obsort.sql'
//
//   Last updated:  17-May-2000
//

SET $all = 1;
SET $pe = 0;

CREATE VIEW mobhdr_obsort AS
  SELECT seqno,                  //  r/o
         obstype, obschar,       //  r/o
         date, time,             //  r/o
         body.len,               //  r/o
         target,                 //  this is the "dest_proc" and will be updated
    FROM index, hdr
   WHERE (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND subtype@hdr = 1) )
;
