//
//-- ODB/SQL file 'mobhdr_obsort.sql'
//
//   Last updated:  11-Mar-2003
//

READONLY;

SET $all = 1;

CREATE VIEW mobhdr_obsort AS
  SELECT seqno,              //  r/o
//       obstype , obschar.codetype,  sensor, //  r/o
         obstype , codetype,  sensor, //  r/o
         date, time,         //  r/o
         body.len,           //  r/o
         numactiveb,         //  r/o
         target  UPDATED,          //  this is the "dest_proc" and will be updated
    FROM index, hdr
   WHERE (   ($all = 1)
	  OR ($all = 0 AND status.active = 1)
	  OR ($all = 2 AND zone@hdr = 1) )
;
