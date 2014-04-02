CREATE VIEW emiskf_atms AS
  SELECT
    satellite_identifier@sat,
    vertco_reference_1,
    date,
    time,
    lldegrees(lon@hdr),
    lldegrees(lat@hdr),
    scanpos@radiance,
    emis_retr,
    fg_depar
  FROM hdr,sat,radiance, body, modsurf, radiance_body
  WHERE
    vertco_reference_1@body in (3,16)
    AND datum_status.blacklisted@body == 1
    AND datum_status.use_emiskf_only@body == 1
    AND datum_event1.contam_cld_flag@body == 0
    AND datum_event1.contam_rain_flag@body == 0
    AND lsm > 0.8
    AND datastream = 0
;
