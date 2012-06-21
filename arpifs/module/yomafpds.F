      MODULE YOMAFPDS

      IMPLICIT NONE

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
! MFPSVT2: field pointer for passive scalar variables
! MFPSPT2: field pointer for surface pressure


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

!     ------------------------------------------------------------------
      END MODULE YOMAFPDS
