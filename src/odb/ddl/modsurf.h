//
// Table Definition: modsurf tables
//

CREATE TABLE modsurf AS (
  lsm                pk9real,     // model land-sea mask
  orography          pk9real,     // model orography 
  snow_depth         pk9real,     // model snow depth (m)
  t2m                pk9real,     // 2m temperature
  tsfc               pk9real,     // temperature of surface
  albedo             pk9real,     // albedo
  windspeed10m       pk9real,     // 10 metre wind speed
);

