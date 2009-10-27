CREATE VIEW emiskf_amsua AS
  SELECT
    satid@sat,
    press@body,
    date@hdr,
    time@hdr,
    lldegrees(lon@hdr),
    lldegrees(lat@hdr),
    fov@atovs,
    mwemis_sat_2@atovs_body,
    fg_depar@body
  WHERE
    press@body == 3
    AND status.blacklisted@body == 1
    AND status.passive@body == 1
    AND event1.datum_redundant@body == 0
    AND predictor_1@atovs_pred > 0.8
;
