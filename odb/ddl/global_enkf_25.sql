//
//-- ODB/SQL file 'global_enkf_25.sql'
//
//   Last updated:  26/03/10
//   By          :  Anne Fouilloux

READONLY;

CREATE VIEW global_enkf_25 AS
  SELECT
    lat,
    lon,
    obstype,
    codetype,
    vertco_reference_1,
    biascorr_fg,
    biascorr,
    obs_error,
    obsvalue,
    hprior@enkf[1:min(25,$nmxenkf)],
   FROM hdr,body,errstat,enkf[1:min(25,$nmxenkf)]
;

