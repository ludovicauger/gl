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
         vertco_reference_1 UPDATED,
         pers_error,
         repres_error,
         bg_refractivity UPDATED,           // possibly updated
         bg_dndz UPDATED,          // possibly updated
         bg_layerno UPDATED             // possibly updated
  FROM   index, hdr, body, errstat
  WHERE  kset = $kset
;
