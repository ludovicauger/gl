//
// Table Definitions: sat (header-like satellite table)
//
CREATE TABLE sat AS (
  satellite_identifier pk1int,     // WMO Satellite platform identifier
  satellite_instrument pk1int,     // WMO Satellite instrument on board

  zenith               pk9real,    // SATELLITE INSTRUMENT ZENITH ANGLE 
  azimuth              pk9real,    // SATELLITE INSTRUMENT AZIMUTH ANGLE
  solar_zenith         pk9real,    // SOLAR ZENITH ANGLE 
  solar_azimuth        pk9real,    // SOLAR AZIMUTH ANGLE

// Why for satellite only?
  gen_centre           pk1int,     // WMO Generating Centre???
  gen_subcentre        pk1int,     // WMO Generating sub-centre???
  datastream           pk1int,     // WMO datastream

  radiance             @LINK,      // Radiance table  (entry point for all atmospheric radiances)
  atovs                @LINK,  
  reo3                 @LINK,      // Retrieval of satellite data (ozone, co2, aerosols, etc.). It will be changed to resat...
  satob                @LINK,      // satob winds
  limb                 @LINK,      // For 2D observation operators?
#ifdef ECMA
  ssmi                 @LINK,      // obsolete table for 1DVAR. Will be removed...
  smos                 @LINK,      // smos satellite 
  scatt                @LINK,      // Scatterometer satellite
  aeolus_hdr           @LINK,      // aeolus ADM
#endif //* ECMA *//
  radar_station        @LINK,      // ??? Meteo-France specific
  radar                @LINK,      // ??? Meteo-France specific
);

