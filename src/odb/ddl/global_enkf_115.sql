//
//-- ODB/SQL file 'global_enkf_115.sql'
//
//   Last updated:  26/03/10
//   By          :  Anne Fouilloux

READONLY;

CREATE VIEW global_enkf_115 AS
  SELECT
    lat,
    lon,
    obstype,
    codetype,
    reportype,
    varno,
    vertco_reference_1,
    stalt,
    orography,
    fg_depar,
    an_depar  UPDATED,
    biascorr_fg,
    biascorr,
    obs_error,
    qc_a,
    qc_l,
    qc_pge  UPDATED,
    obsvalue,
    jacobian_peak,
    jacobian_hpeak,
    hprior@enkf[1:min($NMXENKF,115)],
   FROM hdr,body,errstat,modsurf,ensemble, enkf[1:min($NMXENKF,115)]
   WHERE datum_status.passive = 0
;

