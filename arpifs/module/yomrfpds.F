      MODULE YOMRFPDS



      USE PARFPOS

      IMPLICIT NONE

!     ------------------------------------------------------------------

!     DESCRIPTION OF AUXILARY FIELDS FOR HORIZONTAL POST-PROCESSING

! NFPVSO : number of climatological fields
! CFPVSO : ARPEGE field names of the climatological fields
! NRFPOS : total number of fields in RFPBUF

! MFPGMO : field pointer for output map factor
! MFPGNXO: field pointer for output X-component of rotation matrix
! MFPGNYO: field pointer for output Y-component of rotation matrix
! MFPLSMO: field pointer for output Land-sea mask
! MFPFISO: field pointer for output surface geopotential
! MFPFISI: field pointer for interpolated input surface geopotential
! MFPCSTO: field pointer for output climatological surface temperature
! MFPCSWO: field pointer for output climatological relative surface moisture
! MFPSDO : field pointer for output climatological snow cover
! MFPRSTO: field pointer for output relaxation deep soil temperature
! MFPRSWO: field pointer for output relaxation deep soil moisture
! MFPDSTO: field pointer for output climatological deep soil temperature
! MFPDSWO: field pointer for output climatological relative deep soil moisture
! MFPALBO: field pointer for output Albedo
! MFPEMIO: field pointer for output Emissivity
! MFPDEVO: field pointer for output Standart deviation * g
! MFPVEGO: field pointer for output Vegetation
! MFPGZ0O: field pointer for output Z0*g
! MFPANIO: field pointer for output Anisotropy
! MFPDIRO: field pointer for output Direction
! MFPIVEGO : field pointer for output climatological type of vegetation
! MFPRSMINO: field pointer for output climatological stomatal minimum resistance
! MFPARGO  : field pointer for output climatological percentage of clay within soil
! MFPSABO  : field pointer for output climatological percentage of sand within soil
! MFPD2O   : field pointer for output climatological root depth
! MFPLAIO  : field pointer for output climatological leaf area index
! MFPZ0HO  : field pointer for output climatological roughness length for heat * g
! MFPBSRO  : field pointer for output climatological Z0 of orography (times g)
! MFPBAALO : field pointer for output climatological bareground albedo


      CHARACTER*16 CFPVSO(JPOSVSO) 
      INTEGER NFPVSO 
      INTEGER NRFPOS 
      INTEGER MFPGMO 
      INTEGER MFPGNXO 
      INTEGER MFPGNYO 
      INTEGER MFPLSMO 
      INTEGER MFPFISO 
      INTEGER MFPCSTO 
      INTEGER MFPCSWO 
      INTEGER MFPSDO 
      INTEGER MFPRSTO 
      INTEGER MFPRSWO 
      INTEGER MFPDSTO 
      INTEGER MFPDSWO 
      INTEGER MFPFISI 
      INTEGER MFPALBO 
      INTEGER MFPEMIO 
      INTEGER MFPDEVO 
      INTEGER MFPVEGO 
      INTEGER MFPGZ0O 
      INTEGER MFPANIO 
      INTEGER MFPDIRO 
      INTEGER MFPIVEGO
      INTEGER MFPRSMINO
      INTEGER MFPARGO
      INTEGER MFPSABO
      INTEGER MFPD2O
      INTEGER MFPLAIO
      INTEGER MFPZ0HO
      INTEGER MFPBSRO
      INTEGER MFPBAALO

!     ------------------------------------------------------------------
      END MODULE YOMRFPDS
