 SUBROUTINE CHEM_INIT(YDGEOMETRY,YDML_GCONF,YDML_CHEM)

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
!        18-09, M. Michou, call to ARPEGE-Climat 6.3 chemistry implemented (scheme arpclim_repro)

USE MODEL_CHEM_MOD , ONLY : MODEL_CHEM_TYPE
USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.5   LOCAL VARIABLES
!              ---------------

TYPE(GEOMETRY), INTENT(IN)   :: YDGEOMETRY
TYPE(MODEL_CHEM_TYPE),INTENT(INOUT):: YDML_CHEM
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT):: YDML_GCONF
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
INTEGER(KIND=JPIM)    :: ICC1, ICC2, ICC3, ICHEM

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!#include "chem_init_mocage.intfb.h"
!#include "chem_init_mozart.intfb.h"
#include "tm5_chem_ini.intfb.h"
#include "bascoe_chem_ini.intfb.h"
#include "bascoetm5_chem_ini.intfb.h"
#include "n2o_chem_ini.intfb.h"
#include "suvolc.intfb.h"
#include "linco_chem_ini.intfb.h"
!#include "abor1.intfb.h"
#include "arpclim_chem_ini.intfb.h"


IF (LHOOK) CALL DR_HOOK('CHEM_INIT',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, &
  & YDMP=>YDGEOMETRY%YRMP, YDCOMPO=>YDML_CHEM%YRCOMPO,YDCHEM=>YDML_CHEM%YRCHEM,YGFL=>YDML_GCONF%YGFL)
ASSOCIATE(NCHEM=>YGFL%NCHEM, YCHEM=>YGFL%YCHEM, &
 & CHEM_SCHEME=>YDCHEM%CHEM_SCHEME, IEXTR_FREE=>YDCHEM%IEXTR_FREE, &
 & LCHEM_DIA=>YDCOMPO%LCHEM_DIA)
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
      
       CASE ("bascoe")
      
      CALL BASCOE_CHEM_INI(YGFL)

      CASE ("n2o")
      
      CALL N2O_CHEM_INI

      CASE ("tm5")         
    
      CALL TM5_CHEM_INI(YGFL)
      
      CASE ("bascoetm5")
      
      CALL BASCOETM5_CHEM_INI(YGFL)

      CASE ("linco")         

      CALL LINCO_CHEM_INI(YDGEOMETRY,YDML_GCONF,YDCHEM)

      CASE ("carbontracers") 

      CALL LINCO_CHEM_INI(YDGEOMETRY,YDML_GCONF,YDCHEM)

      CASE ("arpclim_repro")

      CALL ARPCLIM_CHEM_INI(YDGEOMETRY,YGFL,YDCHEM)

      CASE DEFAULT

    END SELECT 


! Find un-used levels in extra arrays 
IF (LCHEM_DIA) THEN       
  ICC1=0
  ICC2=0
  ICC3=0
  IEXTR_FREE(:,:)  = -999_JPIM 
  DO ICHEM=1,NCHEM
  ! Find fields without surface emissions or pseudo-emissions
    IF (.NOT. ( YCHEM(ICHEM)%IGRIBSFC > 0 .OR. TRIM(YCHEM(ICHEM)%CNAME) == 'CH4'&
    & .OR. TRIM(YCHEM(ICHEM)%CNAME) == 'N2O'    .OR.  TRIM(YCHEM(ICHEM)%CNAME) == 'CFC11'&
    & .OR. TRIM(YCHEM(ICHEM)%CNAME) == 'CFC12'  .OR.  TRIM(YCHEM(ICHEM)%CNAME) == 'CFC113'&
    & .OR. TRIM(YCHEM(ICHEM)%CNAME) == 'CFC114' .OR.  TRIM(YCHEM(ICHEM)%CNAME) == 'CCL4'&
    & .OR. TRIM(YCHEM(ICHEM)%CNAME) == 'CH3CCL3'.OR.  TRIM(YCHEM(ICHEM)%CNAME) == 'HCFC22'&
    & .OR. TRIM(YCHEM(ICHEM)%CNAME) == 'HA1301' .OR.  TRIM(YCHEM(ICHEM)%CNAME) == 'HA1211'&
    & .OR. TRIM(YCHEM(ICHEM)%CNAME) == 'CH3BR'  .OR.  TRIM(YCHEM(ICHEM)%CNAME) == 'CHBR3'&
    & .OR. TRIM(YCHEM(ICHEM)%CNAME) == 'CH3CL'&
    & )) THEN 
       ICC1=ICC1+1 
       IEXTR_FREE(1,ICC1)  = ICHEM
     ENDIF 
  ! Find fields without dry dep or nudging at surface
    IF( .NOT. YCHEM(ICHEM)%IGRIBDV > 0 .OR. TRIM(YCHEM(ICHEM)%CNAME) == 'CH4') THEN 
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

