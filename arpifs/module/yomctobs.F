      MODULE YOMCTOBS

      IMPLICIT NONE
      SAVE

!****-------------------------------------------------------------------
!**** /YOMCTOBS/  P. MOLL     91/01
!****                   J. PAILLEUX 91/08 Adds VEGETATION
!****                   P. MOLL     94/08 Adds RAIN and SNOW
!****                   B. Urban    97/02 Adds 5 SURFACE CLIMATOLOGY
!****                                       fields in ECCLI*
!****                   F.Taillefer 97/06 Adds DL and DM
!****-------------------------------------------------------------------
!**  ECxxx : SINGLE-LEVEL CONSTANT FIELDS AT OBS POINTS
!**    albedo, coriolis, emissivity, ?, orography, vegetation,
!**    rain and snow fall
!****-------------------------------------------------------------------

      REAL,ALLOCATABLE:: ECALBE(:) 
      REAL,ALLOCATABLE:: ECCORI(:) 
      REAL,ALLOCATABLE:: ECEMIS(:) 
      REAL,ALLOCATABLE:: ECLSMA(:) 
      REAL,ALLOCATABLE:: ECOROG(:) 
      REAL,ALLOCATABLE:: ECVEGE(:) 
      REAL,ALLOCATABLE:: ECPRWA(:) 
      REAL,ALLOCATABLE:: ECPRSN(:) 
      REAL,ALLOCATABLE:: ECARG(:) 
      REAL,ALLOCATABLE:: ECSAB(:) 
      REAL,ALLOCATABLE:: ECHV(:) 
      REAL,ALLOCATABLE:: ECZ0H(:) 
      REAL,ALLOCATABLE:: ECDL(:) 
      REAL,ALLOCATABLE:: ECDM(:) 
      REAL,ALLOCATABLE:: ECCLITS(:) 
      REAL,ALLOCATABLE:: ECCLITP(:) 
      REAL,ALLOCATABLE:: ECCLIWS(:) 
      REAL,ALLOCATABLE:: ECCLIWP(:) 
      REAL,ALLOCATABLE:: ECCLISN(:) 


!****-------------------------------------------------------------------
      END MODULE YOMCTOBS
