CREATE VIEW bator_hdr_6 AS
SELECT "*@sat","*@limb"
FROM  hdr,sat,limb
WHERE obstype = $limb
