      MODULE YOMMPAUX

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Compute  and communication time for different phases

! TIMARI : real time in micro seconds for computations 
! TIMCOM : real time in micro seconds for communication parts

      REAL TIMARI(20) 
      REAL TIMCOM(20) 

!     ------------------------------------------------------------------

!*    Instrumentation of load imbalance in the Physics code

! NTMTIM     :
! NTMTIM0    :
! NTMIGP     :
! NTMINSUN   :
! NTMNGP     :
! NSTEPLAST  :
! NTMSTIM    :
! NTMISR     :
! NTMSTEP    :
! NTMCOUNT   :
! NTMIGP0    :
! NTMCOUNTSR :

      INTEGER,ALLOCATABLE:: NTMTIM(:) 
      INTEGER,ALLOCATABLE:: NTMIGP(:) 
      INTEGER,ALLOCATABLE:: NTMSTIM(:) 
      INTEGER,ALLOCATABLE:: NTMISR(:) 
      INTEGER,ALLOCATABLE:: NTMSTEP(:) 
      INTEGER,ALLOCATABLE:: NTMCOUNTSR(:) 
      INTEGER NTMTIM0 
      INTEGER NTMINSUN 
      INTEGER NTMNGP 
      INTEGER NSTEPLAST 
      INTEGER NTMCOUNT 
      INTEGER NTMIGP0 
      END MODULE YOMMPAUX
