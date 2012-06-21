//
//-- ODB/SQL file 'hretr_canari_robody.sql'
//
//   Last updated:  12-Aug-2004
//

READONLY;

SET $kset = 0;

CREATE VIEW hretr_canari_robody AS
  SELECT seqno,
         varno,
         vertco_type@body,
#ifdef CANARI
         mf_log_p UPDATED,
#endif
         press UPDATED,
         pers_error,
         repres_error,
         csr_pclear UPDATED,           // possibly updated
         csr_pcloudy UPDATED,          // possibly updated
         surfemiss UPDATED             // possibly updated
  FROM   index, hdr, body, errstat
  WHERE  kset = $kset
;
