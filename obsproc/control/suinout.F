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

#include "implic.h"
!*
!-----------------------------------------------------------------------

!        1.             DEFINE I/O DEVICE NUMBERS                               
!                       -------------------------                               

 1    
     &  CONTINUE                                                                  

!*          1.1         INPUT/OUTPUT/NAMELIST

      NIN     =  5
      CIN     = 'IN'
#ifdef PARAL
#ifdef FUJITSU
      NOUT    =  9
#else
      NOUT    =  6
#endif
      COUT    = 'logfile.%p'
#else
      NOUT    =  6
      COUT    = 'OUT'
#endif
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
