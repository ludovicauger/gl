      MODULE YOMAFPDS



      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!     ABSOLUTE POINTERS OF THE BASIC FIELDS WHICH HAVE BEEN
!        HORIZONTALLY THEN VERTICALLY POST-PROCESSED

! NAFPOS : number of fields
! NFPALEV: maximum number of fields

! MFPUPT2: field pointer for upper air pressure
! MFPAPT2: field pointer for cloud fraction
! MFPUT2 : field pointer for zonal component of wind
! MFPVT2 : field pointer for meridional component of wind
! MFPTT2 : field pointer for temperature
! MFPQT2 : field pointer for specific humidity
! MFPWT2 : field pointer for liquid water
! MFPST2 : field pointer for ice
! MFPWVE2: field pointer for true vertical velocity w
! MFPPDE2: field pointer for n.-h. pressure departure
! MFPVDI2: field pointer for vertical divergence 
! MFPSVT2: field pointer for passive scalar variables
! MFPSPT2: field pointer for surface pressure
! MFPFI2 : field pointer for geopotential

      INTEGER NFPALEV 
      INTEGER NAFPOS 
      INTEGER MFPUT2 
      INTEGER MFPVT2 
      INTEGER MFPTT2 
      INTEGER MFPQT2 
      INTEGER MFPWT2 
      INTEGER MFPST2 
      INTEGER MFPSVT2 
      INTEGER MFPSPT2 
      INTEGER MFPAPT2 
      INTEGER MFPUPT2 
      INTEGER MFPPDE2
      INTEGER MFPVDI2
      INTEGER MFPWVE2
      INTEGER MFPFI2

!     ------------------------------------------------------------------
      END MODULE YOMAFPDS
