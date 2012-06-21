CREATE VIEW cycle_biasprep_satpred AS
SELECT
   predictor[1:16]                //  table atovs_pred
FROM  hdr, sat, atovs, atovs_pred
WHERE  (obstype = $satem)
 AND   (obschar.codetype = $atovs)
