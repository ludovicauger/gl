//
//-- ODB/SQL file 'caifc1.sql'
//
//   Last updated:  25-09-2000
//

CREATE VIEW caifc1 AS
  SELECT seqno,
	 body.len,
	 fg_depar,
         hires[1]
    FROM index, hdr, update
;
