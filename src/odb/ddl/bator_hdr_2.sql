CREATE VIEW bator_hdr_2 AS
SELECT "*@sat","*@radiance","*@atovs"
FROM  hdr,sat,radiance,atovs
WHERE obstype = $satem AND codetype = $atovs
