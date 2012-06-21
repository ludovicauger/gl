      MODULE YOMRES

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Control variables for the restart control

! NFRRES  : frequency of restart write_ups (time-steps)
! NRESTS  : array containing restart write-up steps

! NUMRFS  :  maximum number of concurrent restart files

! NFLREST :  flag set non-zero by signal to indicate that
!            restart files should be written

! NFLSTOP :  flag set non-zero by signal to indicate that
!            execution should stop after writing restart files

! LSDHM   :  .TRUE. if time stamp is written as 'ddddhhmm' ;
!            otherwise time stamp is controled by LINC

      INTEGER, PARAMETER :: JPNWST=40 
      INTEGER, PARAMETER :: JPNRF=4 
      INTEGER NRESTS(0:JPNWST) 

      CHARACTER*8 CRFTIME(JPNRF)
      CHARACTER*14 CTIME 
      CHARACTER*8 CSTEP 
      LOGICAL LRSTEP 
      INTEGER NUMRFS 
      INTEGER N1RFS 
      INTEGER N2RFS 
      INTEGER NFRRES 
      INTEGER NFLSTOP 
      INTEGER NFLREST 
      LOGICAL LSDHM 

      END MODULE YOMRES
