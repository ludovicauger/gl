//-- ODB/SQL file 'prtdpst_robhdr.sql'

CREATE VIEW prtdpst_robhdr AS
  SELECT seqno, body.len,
	 obstype, obschar,
  FROM   index, hdr
