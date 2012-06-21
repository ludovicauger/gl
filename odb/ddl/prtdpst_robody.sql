//-- ODB/SQL file 'prtdpst_robody.sql'

CREATE VIEW prtdpst_robody AS
  SELECT seqno, entryno, varno,
	 press, press_rl,              // body
	 an_depar,final[1], hires[1]   // update
  FROM   index, hdr, body, update
