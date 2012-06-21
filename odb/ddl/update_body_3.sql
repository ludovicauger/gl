//
//-- ODB/SQL file 'update_body_3.sql'
//
//   Last updated:  18-Mar-2004
//
//   To be used in concert with 'update_hdr_3.sql'
//

READONLY;

CREATE VIEW update_body_3 AS
  SELECT seqno, // Must become first
	 press,
	 obsvalue
    FROM hdr, body
   WHERE press IS NOT NULL
     and obsvalue IS NOT NULL
;
