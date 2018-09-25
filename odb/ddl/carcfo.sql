//
//-- ODB/SQL file 'carcfo.sql'
//
//   Last updated:  10-May-2018 (F.Suzat add seqno)
//

UPDATED;

CREATE VIEW carcfo AS
  SELECT  seqno,
          varno READONLY,
          vertco_reference_2,
          mf_log_p
  FROM    hdr,body
;
