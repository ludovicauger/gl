//
//-- ODB/SQL file 'satbody_scat.sql'
//
//   Last updated:  16-Apr-2002
//

UPDATED;

SET $tslot = -1;

CREATE VIEW satbody_scat AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
         nretr_amb@scatt_body,    // r/o
         wvc_qf@scatt_body,       // r/o
         mpc@scatt_body,          // r/o
         azimuth,                 // r/o
         incidence,               // r/o
         Kp,                      // r/o
         invresid_1,              // r/o
         invresid_2,              // r/o
         dirskill,                // r/o
    FROM index, hdr, sat, scatt, scatt_body
   WHERE obstype = $scatt
    AND  (($tslot == -1 AND tslot > 0) OR (tslot == $tslot))
;
