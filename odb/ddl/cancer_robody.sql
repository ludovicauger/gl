//
//-- ODB/SQL file 'cancer_robody.sql'
//
//   Last updated:  10-Oct-2001
//

READONLY;

CREATE VIEW cancer_robody AS
  SELECT seqno,
         varno,
         datum_anflag@body UPDATED,
         vertco_reference_1,
         vertco_reference_2,
#ifdef CANARI
         mf_log_p,
#endif
         an_depar,
         fg_depar,
#ifdef CANARI
         mf_stddev,
#endif
         fg_error,
         final_obs_error,
         qc_l UPDATED,
         qc_a@body UPDATED,
         qc_pge@body UPDATED,
  FROM   index, hdr, body, errstat
;
