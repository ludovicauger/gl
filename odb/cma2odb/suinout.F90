SUBROUTINE SUINOUT

!**** SUBROUTINE SUINOUT - DEFINE INPUT/OUTPUT DEVICE NUMBERS                             

!        D. VASILJEVIC   ECMWF     30/9/94                                      

!**   PURPOSE                                                                   
!     -------                                                                   

!        DEFINE I/O DEVICE NUMBERS                                              

!**   INTERFACE                                                                 
!     ---------                                                                 

!        CALL SUINOUT


!**   METHOD                                                                    
!     ------                                                                    

!**   EXTERNALS
!     ---------


!-----------------------------------------------------------------------        


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMIOD   , ONLY : NIN      ,NOUT     ,NAMLIS   ,NSTDERR
USE YOMCIOD  , ONLY : CIN      ,COUT     ,CNAMLIS  ,CSTDERR
USE YOMMPP   , ONLY : nonparallel

IMPLICIT NONE

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: ilen


!*
!-----------------------------------------------------------------------

!        1.             DEFINE I/O DEVICE NUMBERS                               
!                       -------------------------                               


!*          1.1         INPUT/OUTPUT/NAMELIST

NIN     =  5
CIN     = 'IN'

if (nonparallel == 0) then
#ifdef VPP
  NOUT    =  9
#else
  NOUT    =  6
#endif
!      COUT    = 'logfile.%p'
!      call util_cgetenv('PARALLEL_LOGFILE','logfile.%p',COUT,ilen)

!--   The following definition when used in conjunction with OBSORT
!     enables logfile-output to be suppressed all but proc#1;
!     Can be overridden if the environment variable LOG_FILE_OBSORT 
!     had been set to 'logfile.%p', a recommended value to activate 
!     output again on all processors.

  call util_cgetenv('PARALLEL_LOGFILE','-',COUT,ilen)

else
  NOUT    =  6
  COUT    = 'OUT'
endif

NAMLIS  =  4
CNAMLIS = 'NAMLIS'

!*          1.2         ERROR FILE

NSTDERR = 0
CSTDERR = 'STDERR'
!*                                                                              
!-----------------------------------------------------------------------        

!        2.             RETURN
!                       ------


RETURN
END SUBROUTINE SUINOUT
