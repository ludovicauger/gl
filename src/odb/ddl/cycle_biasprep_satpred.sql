CREATE VIEW cycle_biasprep_satpred AS
SELECT
   lsm,
   orography,
   snow_depth,
   t2m,
   albedo,
   windspeed10m,
   predictor_3,
   predictor_5,
   predictor_9,
   predictor_10,
   predictor_11,
   predictor_12,
   predictor_13,
   predictor_14,
   predictor_15,
   predictor_16,
FROM  hdr, sat, modsurf, atovs, atovs_pred
WHERE  (obstype = $satem)
 AND   (codetype = $atovs)
