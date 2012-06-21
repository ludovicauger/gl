READONLY;

CREATE VIEW fcq_robody_1 AS
SELECT 
   varno, status@body, anflag,                    //  table body
   press_rl, obsvalue, biascorr,
   final                                       //  update
FROM  index, hdr, body, update_1
WHERE  (obstype = $synop)
 AND   ((codetype = 11) OR (codetype = 14))
