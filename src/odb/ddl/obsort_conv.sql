//
//-- ODB/SQL file 'obsort_conv.sql'
//
//   Last updated:  22-Mar-2011
//

READONLY;

SET $all = 1;
SET $pe = 0;

// Make sure the SQL applies only to rows where conv.len@hdr are > 0 :
SAFEGUARD;

CREATE VIEW obsort_conv AS
  SELECT target, seqno, "*@conv"
    FROM index, hdr, conv
   WHERE conv.len > 0
     AND conv.len == hdr.len
     AND (   ($all = 1)
	  OR ($all = 0 AND report_status.active = 1)
	  OR ($all = 2 ) )
     AND obstype IN (1,2,4,5,6) // groupid = 17
     AND  paral($pe, target)
;

