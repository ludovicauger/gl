//
//-- ODB/SQL file 'sathdr_radar.sql'
//
//   Last updated:  24-May-2000
//

SET $tslot = -1;
SET $kset = 0;

CREATE VIEW sathdr_radar AS
  SELECT seqno  READONLY,         // r/o; MUST BECOME FIRST
      satid,
      lat@radar_station, // r/o
      lon@radar_station, // r/o
      stalt@radar_station, // r/o
      antenht@radar_station, // r/o
      ident@radar_station, // r/o
      beamwidth@radar_station, // r/o
  FROM   timeslot_index, index, hdr, sat, radar, radar_station
  WHERE	 obstype = $radar
    AND  (($tslot == -1 AND timeslot > 0) OR (timeslot == $tslot))
    AND kset = $kset
;
