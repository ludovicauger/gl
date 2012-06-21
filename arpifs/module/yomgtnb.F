      MODULE YOMGTNB

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffer for fourier array time - acc. of physical tendencies (NMI)

! NLENGTNB : length of buffer
! NWFADT   : number of fourier components on computational sphere
!            to be retained consistent with filtering parameters on
!            real sphere taking into account rotation and stretching
! GTNBUF(NLENGTNB)      : buffer
! NSTAGTNB(NDGSA:NDGEN) : start adresses for packets within buffer

      INTEGER NLENGTNB 
      INTEGER NWFADT 

      REAL,ALLOCATABLE:: GTNBUF(:) 
      INTEGER,ALLOCATABLE:: NSTAGTNB(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMGTNB
