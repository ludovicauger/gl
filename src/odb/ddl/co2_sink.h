//
// Table Definition: co2_sink tables
//
CREATE TABLE co2_sink AS (
// only created if LCO2 is TRUE - probably obsolete - code will have to be cleaned...
  co2bg_s          pk9real,               // Strat. CO2 BACKGROUND
  co2er_s          pk9real,               // Strat. CO2 BACKGROUND ERROR
  co2aner_s        pk9real,               // Strat. CO2 ANALYSIS ERROR
  co2inc_s         pk9real,               // Strat. CO2 INCREMENT
  co2_s[$NMXUPD]   pk9real,               // Strat. CO2, per NRESUPD
  co2bg_t          pk9real,               // Trop. CO2 BACKGROUND
  co2er_t          pk9real,               // Trop. CO2 BACKGROUND ERROR
  co2aner_t        pk9real,               // Trop. CO2 ANALYSIS ERROR
  co2inc_t         pk9real,               // Trop. CO2 INCREMENT
  co2_t[$NMXUPD]   pk9real,               // Trop. CO2, per NRESUPD
  tropo            pk9real,               // Tropopause level
);

