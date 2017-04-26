 SUBROUTINE GHG_MAIN( KIDIA, KFDIA, KLON, KLEV, KFLDX, KLEVX, KTRAC, PTSTEP, PRS1, &  
    & PLRCH4, PCFLX, PGFL, PTENGFL, PEXTRA, PCEN, PTENC ) 

!     PURPOSE.
!     --------
!     Apply surface flux sources/sinks for GHG 
!       GHG CH4 Tendencies 
!       GHG CO2 aircraft emissions
!
!**   INTERFACE.
!     ----------
!          *GHG_MAIN *CHEM_MAIN_LAYER .


! INPUTS:
!  -------

! INPUTS/OUTPUTS:

!-----------------------------------------------------------------------

!     Externals.
!     ---------


!     Author
!    --------
!         2016-09-12, J. Flemming 

!    
!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCHEM  , ONLY : YRCHEM, IEXTR_CH,  IEXTR_EM
USE YOMCOMPO , ONLY : YRCOMPO
USE YOM_YGFL , ONLY : YGFL
USE YOMGRIB  , ONLY : NGRBGHG

!-----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KTRAC
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVX, KFLDX
REAL(KIND=JPRB),INTENT(IN)    :: PTSTEP
REAL(KIND=JPRB), INTENT(IN)      :: PGFL(KLON,KLEV,YGFL%NDIM), PTENGFL(KLON,KLEV,YGFL%NDIM1)
REAL(KIND=JPRB), INTENT(IN)      :: PLRCH4(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PRS1(KLON,0:KLEV)
REAL(KIND=JPRB),INTENT(INOUT) :: PEXTRA(KLON,KLEVX,KFLDX)
REAL(KIND=JPRB),INTENT(IN)    :: PCFLX(KLON,KTRAC)
REAL(KIND=JPRB),INTENT(INOUT) :: PTENC(KLON,KLEV,KTRAC)
REAL(KIND=JPRB),INTENT(IN)    :: PCEN(KLON,KLEV,KTRAC)

!-----------------------------------------------------------------------
! local variables  
INTEGER(KIND=JPIM) :: JL, JK, JT, IPCO2, IPCH4, IACCO2
INTEGER(KIND=JPIM), PARAMETER :: ITMODE=1  ! use MMR for loss tendency before emissions update 
!INTEGER(KIND=JPIM), PARAMETER :: ITMODE=2 ! use MMR                    after emissions update 
REAL(KIND=JPRB)    :: ZDELP(KLON,KLEV) 
REAL(KIND=JPRB)    :: ZTENC1(KLON,KLEV),  ZTENC2(KLON,KLEV)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "chem_emi3d.intfb.h"
#include "chem_inext.intfb.h"
#include "abor1.intfb.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GHG_MAIN',0,ZHOOK_HANDLE)
ASSOCIATE( LCHEM_DIA=>YRCOMPO%LCHEM_DIA, LGHG_ACCO2=>YRCOMPO%LGHG_ACCO2, YGHG=>YGFL%YGHG, & 
 & YEXT=>YGFL%YEXT, NGFL_EXT=>YGFL%NGFL_EXT, &
 & NCHEM=>YGFL%NCHEM, NACTAERO=>YGFL%NACTAERO, YLRCH4=>YGFL%YLRCH4, &
 & NGHG=>YGFL%NGHG, IEXTR_FREE=>YRCHEM%IEXTR_FREE)
 

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
     ZDELP(JL,JK) = PRS1(JL,JK)- PRS1(JL,JK-1)
   ENDDO
ENDDO

IPCO2=-999_JPIM
IPCH4=-999_JPIM

DO JT=1,NGHG
   IF (YGHG(JT)%IGRBCODE == NGRBGHG(1) ) IPCO2=JT
   IF (YGHG(JT)%IGRBCODE == NGRBGHG(2) ) IPCH4=JT
ENDDO

! Apply CH4 tendencies 
! GHG always first position in PTENC  - see gems_init.f90
! CH4 
IF(IPCH4 >= 0 ) THEN
  ZTENC1(KIDIA:KFDIA,1:KLEV) = PTENC(KIDIA:KFDIA,1:KLEV,IPCH4) 
  IF (ITMODE == 1 ) THEN 
    PTENC(KIDIA:KFDIA,1:KLEV,IPCH4) = PTENC(KIDIA:KFDIA,1:KLEV,IPCH4) - &
   &     PLRCH4(KIDIA:KFDIA,1:KLEV)*PGFL(KIDIA:KFDIA,1:KLEV,YGHG(IPCH4)%MP9_PH)
  ENDIF  
  IF (ITMODE == 2 ) THEN 
     PTENC(KIDIA:KFDIA,1:KLEV,IPCH4) = PTENC(KIDIA:KFDIA,1:KLEV,IPCH4) - &
  &     PLRCH4(KIDIA:KFDIA,1:KLEV)*PCEN(KIDIA:KFDIA,1:KLEV,IPCH4)
  ENDIF 
!  IF (ANY ( PGFL(KIDIA:KFDIA,1:KLEV,YLRCH4%MP9_PH)- PLRCH4(KIDIA:KFDIA,1:KLEV)  .NE. 0.0_JPRB )) THEN 
!   print*, ' CH4 tendencies wrong ? ' 
!  ENDIF 

! budget CH4 tendencies 
  IF (LCHEM_DIA) THEN
  ZTENC2(KIDIA:KFDIA,1:KLEV) = PTENC(KIDIA:KFDIA,1:KLEV,IPCH4) 
   ! CH4 chemistry tendency in diagnostics arrays 
    CALL CHEM_INEXT(KIDIA, KFDIA, KLON, KLEV,  1, 1,  ZDELP, &
   & PTSTEP, ZTENC2, ZTENC1, PEXTRA(:,NCHEM+NACTAERO+IPCH4, IEXTR_CH))
  ENDIF
ENDIF


! add CO2 aircraft emissions 
IF (IPCO2 > 0 .AND. LGHG_ACCO2 ) THEN
  IACCO2=-999_JPIM
  DO JT=1,NGFL_EXT
    IF ( TRIM(YEXT(JT)%CNAME) == 'EMIACCO2') IACCO2 = JT
  ENDDO
! the should be a flag to add CO2 aircraft emissions 
  IF ( IACCO2 > 0 ) THEN
    ZTENC1(KIDIA:KFDIA,1:KLEV) = PGFL(KIDIA:KFDIA,1:KLEV,YEXT(IACCO2)%MP9_PH)
    ZTENC2(KIDIA:KFDIA,1:KLEV) = PTENC(KIDIA:KFDIA,1:KLEV,IPCO2)
    CALL  CHEM_EMI3D&
       & ( KIDIA , KFDIA  , KLON , KLEV , ZDELP, ZTENC1, ZTENC2, PTENC(:,:,IPCO2))
! budget CO2 aircraft emissions 
    IF (LCHEM_DIA) THEN 
      
      CALL CHEM_INEXT(KIDIA, KFDIA, KLON, KLEV, 1, 1, ZDELP, PTSTEP, PTENC(:,:,IPCO2), & 
      & ZTENC2, PEXTRA(:,IEXTR_FREE(1,5), IEXTR_EM))
    ENDIF
     ELSE ! no for ACCO2 yet 
    CALL ABOR1(" 3d EMIAC CO2 field not defined - check namelist ")
  ENDIF
ENDIF


! budget CO2 and CH4 surface emissions 
IF (LCHEM_DIA) THEN
  DO JT=1,NGHG
    DO JL=KIDIA,KFDIA
     ! GHG always in position 1 and 2 
      PEXTRA(JL,JT+NCHEM+NACTAERO, IEXTR_EM) = PEXTRA(JL,JT+NCHEM+NACTAERO, IEXTR_EM )- PCFLX(JL,JT) * PTSTEP
    ENDDO
  ENDDO
ENDIF



!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GHG_MAIN',1,ZHOOK_HANDLE)
END SUBROUTINE GHG_MAIN
