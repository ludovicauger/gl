      MODULE YOMPPW

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------
!*    POST PROCESSING WORKING 

! XPLEV(NFLEV)  : array containing pressure levels (in Pascal)
! NFPP3E : number of "extra" 3-D  fields in pres.lev. post-processing
! NFMP3E : number of "extra" 3-D  fields in model lev. post-processing
! NG3D1P : number of 3-D fields in pressure level post-processing
! NG3D1M : number of 3-D fields in model level post-processing

      REAL,ALLOCATABLE:: XPLEV(:) 
      INTEGER NFPP3E 
      INTEGER NG3D1P 
      INTEGER NFMP3E 
      INTEGER NG3D1M 





!     ------------------------------------------------------------------
      END MODULE YOMPPW
