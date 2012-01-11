READONLY;

CREATE VIEW fcq_robody_1 AS
SELECT 
   varno, datum_status@body, datum_anflag,                    //  table body
   vertco_reference_2, obsvalue, biascorr,
   final                                       //  update
FROM  index, hdr, body, update_1
WHERE  (obstype = $synop)
 AND   ((codetype = 11) OR (codetype = 14))
