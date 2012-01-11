//
// Table Definitions: radiance (header-like table for all radiances)
//
CREATE TABLE radiance AS (
  scanline            pk1int,   // Scan line number
  scanpos             pk1int,   // Position number along scan / Field of View number
  orbit               pk1int,   // Orbit number
  typesurf            pk1int,   // Type of surface

// Children tables
  allsky              @LINK,    // allsky/mwave processing
  co2_sink            @LINK,    // CO2 sink variables (obsolete?)
  cloud_sink          @LINK,    // processing of cloud sink variables, still unclear...
#ifdef ECMA
  iasi                @LINK,    // specific entries (from bufr2odb) for IASI - for post-processing only
#endif
  surfemiss           @LINK,    //  surface emissivity processing, still unclear...
);

