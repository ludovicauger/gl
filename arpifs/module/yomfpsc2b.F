      MODULE YOMFPSC2B

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Control variables for Scan2m Full-POS subrows

! NFPROF      : number of active point in each post-processing sub-row
!               (DM-LOCAL)
! NFPINT(1,.) : number of points to be computed through 12-points 
!               interpolations (DM-LOCAL)
! NFPINT(2,.) : number of points to be computed through averaging of a box
!               (DM-LOCAL)
! NFPSORT     : pointer of the interlaced post-processing points in the 
!               sorted array (DM-LOCAL)
! NFPSTAP     : sub-row start pointer for each row (DM-LOCAL)

!     INTEGER NFPROF(NFPTBSRL)
!     INTEGER NFPSORT(NFPROMAL,NFPTBSRL)
!     INTEGER NFPSTAP(ISLBRN:ISLBRX)
!       (see SUFPSC2B for definition of ISLBRN and ISLBRX).
!     INTEGER NFPINT(2,NFPTBSRL)

      INTEGER,ALLOCATABLE:: NFPROF(:) 
      INTEGER,ALLOCATABLE:: NFPSORT(:,:) 
      INTEGER,ALLOCATABLE:: NFPSTAP(:) 
      INTEGER,ALLOCATABLE:: NFPINT(:,:) 




!     ------------------------------------------------------------------
      END MODULE YOMFPSC2B
