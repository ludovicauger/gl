 SUBROUTINE CHEM_INIT(YDGEOMETRY)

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




USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCHEM  , ONLY : YRCHEM
USE YOMCOMPO , ONLY : YRCOMPO
USE YOM_YGFL , ONLY : YGFL
IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.5   LOCAL VARIABLES
!              ---------------

TYPE(GEOMETRY), INTENT(IN)   :: YDGEOMETRY
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
INTEGER(KIND=JPIM)    :: ICC1, ICC2, ICC3, ICHEM

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!#include "chem_init_mocage.intfb.h"
!#include "chem_init_mozart.intfb.h"
#include "tm5_chem_ini.intfb.h"
#include "suvolc.intfb.h"
#include "linco_chem_ini.intfb.h"
!#include "abor1.intfb.h"


IF (LHOOK) CALL DR_HOOK('CHEM_INIT',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NCHEM=>YGFL%NCHEM, YCHEM=>YGFL%YCHEM, &
 & CHEM_SCHEME=>YRCHEM%CHEM_SCHEME, IEXTR_FREE=>YRCHEM%IEXTR_FREE, &
 & LCHEM_DIA=>YRCOMPO%LCHEM_DIA)

!*             Init chem scheme 
!              ---------------


   SELECT CASE (TRIM(CHEM_SCHEME))

!      CASE ("mocage")         
         
!      CALL CHEM_INIT_MOCAGE  

      CASE ("decay")         
         
      CALL SUVOLC(YDGEOMETRY)
      
!      CASE ("mozart")         
!         
!      CALL CHEM_INIT_MOZART
      
      CASE ("tm5")         
    
      CALL TM5_CHEM_INI 
      
      CASE ("linco")         

      CALL LINCO_CHEM_INI(YDGEOMETRY)

      CASE DEFAULT

    END SELECT 


! Find un-used levels in extra arrays 
IF (LCHEM_DIA) THEN       
  ICC1=0
  ICC2=0
  ICC3=0
  IEXTR_FREE(:,:)  = -999_JPIM 
  DO ICHEM=1,NCHEM
  ! Find fields without surface emissions 
    IF (.NOT. ( YCHEM(ICHEM)%IGRIBSFC > 0 .OR. TRIM(YCHEM(ICHEM)%CNAME) == 'CH4')) THEN 
       ICC1=ICC1+1 
       IEXTR_FREE(1,ICC1)  = ICHEM
     ENDIF 
  ! Find fields without dry dep 
    IF( .NOT. YCHEM(ICHEM)%IGRIBDV > 0 ) THEN 
       ICC2=ICC2+1 
       IEXTR_FREE(2,ICC2)  = ICHEM
     ENDIF 
    ! Find fields without wetdep  
    IF( .NOT. YCHEM(ICHEM)%HENRYA > 0  ) THEN 
      ICC3=ICC3+1 
      IEXTR_FREE(3,ICC3)  = ICHEM
    ENDIF 
  ENDDO 
ENDIF

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CHEM_INIT',1,ZHOOK_HANDLE)
END SUBROUTINE CHEM_INIT 

