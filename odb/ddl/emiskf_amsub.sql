CREATE VIEW emiskf_amsub AS
  SELECT
    satellite_identifier@sat,
    vertco_reference_1@body,
    date@hdr,
    time@hdr,
    lldegrees(lon@hdr),
    lldegrees(lat@hdr),
    scanpos@radiance,
    emis_retr,
    fg_depar@body
  FROM hdr,sat,radiance, modsurf, body, radiance_body
  WHERE
    vertco_reference_1@body == 1
    AND datum_status.blacklisted@body == 1
    AND datum_status.use_emiskf_only@body == 1
    AND datum_event1.contam_cld_flag@body == 0
    AND lsm > 0.8
    AND datastream = 0
;
