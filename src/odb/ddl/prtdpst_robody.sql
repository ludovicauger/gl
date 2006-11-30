//
//-- ODB/SQL file 'prtdpst_robody.sql'
//
//   Last updated:  10-Oct-2001
//

CREATE VIEW prtdpst_robody AS
  SELECT seqno, entryno, varno,
	 press, press_rl, an_depar,  // body
	 final, hires                // update[1]
  FROM   index, hdr, body, update[1]
