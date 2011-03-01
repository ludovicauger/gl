//
// To update new (23/1/04) aux[1] & aux[2] words
// i.e. aux_1 & aux_2 at body with (ff,dd) & (dd,ff)
// for u & v respectively
// 
// In the past (when ODB was created from ECMA-file, not BUFR),
// aux1@body for u-component used to contain wind force (ff)
// and v-component's aux1 contained (an incorrect!) direction (dd)
//
// This massage should be run *after* MKCMARPL has been finished
// so that MeteoFrance (if run with MKCMARPL=.false.) would
// benefit from this result, too (see ifs/obs_preproc/suobs.F90)
//
// Reason for the fuss: Postprocessing of wind speeds and direction
//                      and passing them to graphics program
// It is nice (and inexpensive) to pull (say) u-component
// and get ff := aux_1@body & dd := aux_2@body
//  or alternatively get for v-component (note 1 & 2 swapped!)
// ff := aux_2@body & dd := aux_1@body
//
// Otherwise quering these things under current ODB/SQL would
// be very very expensive
//
// Created: 23/1/04, Sami Saarinen
//

SET $tslot = -1;

UPDATED;
CREATE VIEW windaux AS
  SELECT seqno READONLY, 
	 vertco_reference_1 READONLY,
	 varno READONLY,
	 obsvalue READONLY,
         aux[1], aux[2] // both updated
    FROM timeslot_index, index, hdr, body
   WHERE  (($tslot == -1 AND timeslot@timeslot_index > 0) OR (timeslot@timeslot_index == $tslot))
     AND (obstype = $scatt OR $satem > obstype >= $synop)
     AND varno IN ( $u, $v, $u10m, $v10m, $scatdd, $scatff )
;
