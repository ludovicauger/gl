CREATE VIEW emiskf_amsub AS
  SELECT
    satellite_identifier@sat,
    vertco_reference_1@body,
    date@hdr,
    time@hdr,
    lldegrees(lon@hdr),
    lldegrees(lat@hdr),
    scanpos@radiance,
    mwemis_sat_2@surfemiss_body,
    fg_depar@body
  FROM hdr,sat,radiance, atovs, modsurf, surfemiss_body, body, surfemiss_body
  WHERE
    vertco_reference_1@body == 1
    AND datum_status.blacklisted@body == 1
    AND datum_status.passive@body == 1
    AND datum_event1.datum_redundant@body == 0
    AND lsm > 0.8
;
