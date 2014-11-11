 SUBROUTINE CHEM_INIT 

!**   DESCRIPTION 
!     ----------
!
!   init routine for IFS chemistry 
!
!
!
!**   INTERFACE.
!     ----------
!          *CHEM_INIT* IS CALLED FROM *CNT4*.
!

!     Externals.  
!     ---------                  
!                 CHEM_INIT_MOCAGE   
!                 CHEM_INIT_MOZART   
!                 CHEM_INIT_TM5   

!
!     AUTHOR.
!     -------
!        JOHANNES FLEMMING  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2009-09-11




USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE CHEM_MIX, ONLY : CHEM_SCHEME
USE YOMLUN   , ONLY : NULOUT 

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.5   LOCAL VARIABLES
!              ---------------

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!#include "chem_init_mocage.intfb.h"
!#include "chem_init_mozart.intfb.h"
#include "tm5_chem_ini.intfb.h"
#include "suvolc.intfb.h"
!#include "abor1.intfb.h"


IF (LHOOK) CALL DR_HOOK('CHEM_INIT',0,ZHOOK_HANDLE)

!*             Init chem scheme 
!              ---------------


   SELECT CASE (TRIM(CHEM_SCHEME))

!      CASE ("mocage")         
         
!      CALL CHEM_INIT_MOCAGE  

      CASE ("decay")         
         
      CALL SUVOLC  
      
!      CASE ("mozart")         
!         
!      CALL CHEM_INIT_MOZART
      
      CASE ("tm5")         

      write(NULOUT,*)'DEBUG: CHEM-INIt 1.0'
    
      CALL TM5_CHEM_INI 
      
      CASE DEFAULT

    END SELECT 

IF (LHOOK) CALL DR_HOOK('CHEM_INIT',1,ZHOOK_HANDLE)
END SUBROUTINE CHEM_INIT 

