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


!     ------------------------------------------------------------------
      END MODULE YOMRFPDS
