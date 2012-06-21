      MODULE YOMMARS

      IMPLICIT NONE
      SAVE

!       JPFILN : max. number of files that can be read
!       JPXDATE: max. number of different dates that can be extracted from 
!                multigrib files
!       IYY    : year of century. REf. time of data. date and time of start 
!                of averaging or accumulation
!       IMM    : Month
!       IDD    : day
!       IHH    : hour
!       INN    : minutes
!       ITUI   : time unit indicator
!       IP1    : time period 1
!       IP2    : time period 2
!       ITRI   : time range indicator
!  ****** index 0 indicates the value to be written on file *******
      INTEGER, PARAMETER :: JPFILN=10 
      CHARACTER*80 CLFILN(JPFILN) 
      INTEGER, PARAMETER :: JPXDATE=10 
      INTEGER IYY(0:JPXDATE) 
      INTEGER IMM(0:JPXDATE) 
      INTEGER IDD(0:JPXDATE) 
      INTEGER IHH(0:JPXDATE) 
      INTEGER INN(0:JPXDATE) 
      INTEGER ITUI(0:JPXDATE) 
      INTEGER IP1(0:JPXDATE) 
      INTEGER IP2(0:JPXDATE) 
      INTEGER ITRI(0:JPXDATE) 
      END MODULE YOMMARS
