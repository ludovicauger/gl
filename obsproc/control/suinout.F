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


      USE YOMIOD   , ONLY : NIN      ,NOUT     ,NAMLIS   ,NSTDERR
      USE YOMCIOD  , ONLY : CIN      ,COUT     ,CNAMLIS  ,CSTDERR
      USE YOMMPP   , ONLY : nonparallel

#include "implic.h"
!*
!-----------------------------------------------------------------------

!        1.             DEFINE I/O DEVICE NUMBERS                               
!                       -------------------------                               

 1    CONTINUE

!*          1.1         INPUT/OUTPUT/NAMELIST

      NIN     =  5
      CIN     = 'IN'

      if (nonparallel == 0) then
#ifdef FUJITSU
         NOUT    =  9
#else
         NOUT    =  6
#endif
c      COUT    = 'logfile.%p'
c      call util_cgetenv('PARALLEL_LOGFILE','logfile.%p',COUT,ilen)

c--   The following definition when used in conjunction with OBSORT
c     enables logfile-output to be suppressed all but proc#1;
c     Can be overridden if the environment variable LOG_FILE_OBSORT 
c     had been set to 'logfile.%p', a recommended value to activate 
c     output again on all processors.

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

 2    
     &  CONTINUE                                                                  
      RETURN
      END SUBROUTINE SUINOUT
