SUBROUTINE TURBULENCE_LAYER( &
 ! Input quantities
 & KDIM, PAUX, state, tendency, PRAD, &
 ! Input/Output quantities
 &  AUXL, GEMSL, PSURF, SURFL, FLUX, PDIAG, PERTL, LLKEYS, PDDHS,  & 
 ! Output tendencies
 &  tendency_loc)

!**** *TURBULENCE_LAYER* - Layer routine calling turbulence scheme

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions
! PAUX     : Derived variables for general auxiliary quantities
! state    : Derived variable for model state
! tendency : D. V. for model tendencies (entering convection) from processes before 
! PRAD     : Derived variable for radiative quantites

!     ==== Input/output ====
! AUXL     : Derived variable for local auxiliary quantities
! GEMSL    : Derived variable for local GEMS quantities
! PSURF    : Derived variable for general surface quantities
! SURFL    : Derived variable for local surface quantities
! FLUX     : Derived variable for fluxes
! PDIAG    : Derived variable for diagnostics quantities
! PERTL    : Derived variable for local perturbation to physics
! LLKEYS   : Derived variable for local keys
! PDDHS    : Derived variable for surface DDH quantities

!    ==== Output tendencies from convection ====
! tendency_loc :  Output process tendencies


!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!      Original : 2012-11-26  F. VANA (c) ECMWF

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMPHYDER, ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, &
  &  AUX_DIAG_LOCAL_TYPE, SURF_AND_MORE_TYPE, SURF_AND_MORE_LOCAL_TYPE, &
  &  FLUX_TYPE, GEMS_LOCAL_TYPE, AUX_DIAG_TYPE,PERTURB_LOCAL_TYPE, &
  &  KEYS_LOCAL_TYPE, DDH_SURF_TYPE, AUX_RAD_TYPE
USE SURFACE_FIELDS_MIX , ONLY : YRSURF
USE YOMPHY2  , ONLY : YRPHY2
USE YOECLDP  , ONLY : YRECLDP, NCLDQI, NCLDQL
USE YOMCTESSELDIM, ONLY: IKVTYPES,IKDHVCO2S,IKDHFCO2S,IKDHVVEGS,IKDHFVEGS
USE YOEPHY   , ONLY : YREPHY
USE YOMCST   , ONLY :  RCPD
USE YOMMCC   , ONLY : YRMCC

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (STATE_TYPE)              , INTENT (IN)   :: state
TYPE (STATE_TYPE)              , INTENT (IN)   :: tendency
TYPE (AUX_RAD_TYPE)            , INTENT (IN)   :: PRAD
TYPE (AUX_DIAG_LOCAL_TYPE)     , INTENT(INOUT) :: AUXL
TYPE (GEMS_LOCAL_TYPE)         , INTENT(INOUT) :: GEMSL
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT) :: PSURF
TYPE (SURF_AND_MORE_LOCAL_TYPE), INTENT(INOUT) :: SURFL
TYPE (FLUX_TYPE)               , INTENT(INOUT) :: FLUX
TYPE (AUX_DIAG_TYPE)           , INTENT(INOUT) :: PDIAG
TYPE (PERTURB_LOCAL_TYPE)      , INTENT(INOUT) :: PERTL
TYPE (KEYS_LOCAL_TYPE)         , INTENT(INOUT) :: LLKEYS
TYPE (DDH_SURF_TYPE)           , INTENT(INOUT) :: PDDHS
TYPE (STATE_TYPE)              , INTENT(INOUT) :: tendency_loc

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IDUMVDF, JL
CHARACTER(LEN=1)  :: CLCONF
REAL(KIND=JPRB) :: ZRCPD
REAL(KIND=JPRB) :: ZVAR(KDIM%KLON,KDIM%KLEV), ZZINV(KDIM%KLON), ZR0VT(KDIM%KLON), ZEVAPMU(KDIM%KLON)
REAL(KIND=JPRB) :: ZAN(KDIM%KLON)                                    !CTESSEL
REAL(KIND=JPRB) :: ZRD(KDIM%KLON)                                    !CTESSEL
REAL(KIND=JPRB) :: ZRSOIL_STR(KDIM%KLON)                             !CTESSEL
REAL(KIND=JPRB) :: ZDHCO2S(KDIM%KLON,IKVTYPES,IKDHVCO2S+IKDHFCO2S)   !CTESSEL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "vdfouter.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TURBULENCE_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(LBFASCO2=>YREPHY%LBFASCO2, LBUD23=>YREPHY%LBUD23, &
 & LNEMOLIMTHK=>YRMCC%LNEMOLIMTHK, &
 & YSD_VD=>YRSURF%YSD_VD, YSD_VF=>YRSURF%YSD_VF, YSD_WS=>YRSURF%YSD_WS, &
 & YSP_RR=>YRSURF%YSP_RR, YSP_SB=>YRSURF%YSP_SB, YSP_SG=>YRSURF%YSP_SG, &
 & YSP_SL=>YRSURF%YSP_SL, TSPHY=>YRPHY2%TSPHY)

!     ------------------------------------------------------------------

!*         0.     SETUP OF LOCAL ARRAYS

CLCONF='F'  !  Not needed. It just has to be anything else from 'T', so why not 'F' :-)

IDUMVDF=0
ZRCPD=1.0_JPRB/RCPD

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL VDFMAINS

IF ( .NOT. LBFASCO2 ) THEN
  CALL VDFOUTER (CLCONF,&
    & KDIM%KIDIA  , KDIM%KFDIA  , KDIM%KLON   , KDIM%KLEV   , KDIM%KLEVS  , KDIM%KTILES , IKVTYPES, &
    & GEMSL%ITRAC  , KDIM%KLEVSN , KDIM%KLEVI  , KDIM%KDHVTLS, KDIM%KDHFTLS, KDIM%KDHVTSS, KDIM%KDHFTSS, &
    & KDIM%KDHVTTS, KDIM%KDHFTTS, KDIM%KDHVTIS, KDIM%KDHFTIS, &
    & IKDHVCO2S,IKDHFCO2S,IKDHVVEGS,IKDHFVEGS,&
    & TSPHY  , PSURF%ITVL   , PSURF%ITVH   , IDUMVDF, PSURF%PCVL   , PSURF%PCVH   , &
    & PSURF%PLAIL  , PSURF%PLAIH  , PSURF%PSP_SG(:,YSP_SG%YF%MP9),PSURF%PSP_SG(:,YSP_SG%YR%MP9), PAUX%PMU0 , SURFL%ZHSDFOR, &
    !  & ZR0VT  , &
    & state%u     , state%v     , state%T     , state%q     , &
    & state%cld(:,:,NCLDQL) , state%cld(:,:,NCLDQI) , state%a , GEMSL%ZCEN   , &
    & PAUX%PAPRS  , PAUX%PAPRSF , PAUX%PGEOM1 , PAUX%PGEOMH , PAUX%PGELAT , PSURF%PSP_RR(:,YSP_RR%YT%MP9) , &
    & PSURF%PSP_SB(:,:,YSP_SB%YT%MP9) , PSURF%PSP_SB(:,:,YSP_SB%YQ%MP9)   , &
    & FLUX%PFRSO(:,KDIM%KLEV)   , FLUX%PFRTH(:,KDIM%KLEV)   , PSURF%PEMIS  , PRAD%PHRLW  , PRAD%PHRSW  , &
    & PSURF%PSP_SG(:,YSP_SG%YT%MP9)    , PSURF%PSP_SB(:,:,YSP_SB%YTL%MP9) , &
    & PSURF%PSP_SL(:,YSP_SL%YLICD%MP9) , PSURF%PSP_SL(:,YSP_SL%YLICT%MP9) , &
    & PSURF%PSP_SL(:,YSP_SL%YLMLT%MP9) , &
    & PSURF%PSD_VF(:,YSD_VF%YSST%MP)   , PSURF%ISOTY  , SURFL%ZFRTI  , SURFL%ZALBTI , SURFL%ZWLMX  , &
    & PSURF%PSD_WS(:,YSD_WS%YCHAR%MP)  , PSURF%PSD_VF(:,YSD_VF%YUCUR%MP), PSURF%PSD_VF(:,YSD_VF%YVCUR%MP), &
    & PSURF%PSD_WS(:,YSD_WS%YUSTOKES%MP),PSURF%PSD_WS(:,YSD_WS%YVSTOKES%MP), &
    & AUXL%ZTSKRAD, GEMSL%ZCFLX  , AUXL%ZSOTEU , AUXL%ZSOTEV , AUXL%ZSOBETA, &
    & SURFL%ZTHKICE, SURFL%ZSNTICE, &
    & LNEMOLIMTHK, &
    ! OUTPUT
    & GEMSL%ZAZ0M  , GEMSL%ZAZ0H  , &
    & PDIAG%PVDIS  , PDIAG%PVDISG, PERTL%ZDISSGW, FLUX%PFTLHEV, FLUX%PFTLHSB, FLUX%PFWSB  , ZVAR , &
    & PSURF%PSD_VD(:,YSD_VD%Y10U%MP)  , PSURF%PSD_VD(:,YSD_VD%Y10V%MP )  , PSURF%PSD_VD(:,YSD_VD%Y2T%MP)  , &
    & PSURF%PSD_VD(:,YSD_VD%Y2D%MP)  , PSURF%PQCFL  , ZZINV  , PSURF%PSD_VD(:,YSD_VD%YBLH%MP)   , &
    & PSURF%PSD_VD(:,YSD_VD%Y10NU%MP) , PSURF%PSD_VD(:,YSD_VD%Y10NV%MP) , PSURF%PSD_VD(:,YSD_VD%YZUST%MP) , &
    & SURFL%ZFRSOTI, SURFL%ZEVAPSNW , ZEVAPMU , PDIAG%PI10FG  , PDIAG%IPBLTYPE, &
    ! Input tendencies
    & tendency%T, tendency%q, tendency%cld(:,:,NCLDQL), tendency%cld(:,:,NCLDQI), &
    & tendency%a, tendency%u, tendency%v, &
    ! OUTPUT TENDENDCIES
    & tendency_loc%T, tendency_loc%q, tendency_loc%cld(:,:,NCLDQL), tendency_loc%cld(:,:,NCLDQI), &
    &   tendency_loc%a, tendency_loc%u, tendency_loc%v, &
    & GEMSL%ZTENC  , PSURF%PTLE1  , &
    ! UPDATED FIELDS FOR TILES
    & PSURF%PUSTRTI, PSURF%PVSTRTI, PSURF%PAHFSTI, PSURF%PEVAPTI, PSURF%PTSKTI , &
    & SURFL%ZAHFTRTI, &
    !-UPDATED FIELDS FOR VEGETATION TYPES
    & SURFL%ZANDAYVT,SURFL%ZANFMVT,&
    ! FLUX OUTPUTS
    & FLUX%PDIFTS , FLUX%PDIFTQ , FLUX%PDIFTL , FLUX%PDIFTI , FLUX%PSTRTU , FLUX%PSTRTV , FLUX%PTOFDU , FLUX%PTOFDV , &
    & FLUX%PSTRDU , FLUX%PSTRDV , PDIAG%Pkh_vdf, &
    & ZAN    , PSURF%PSD_VD(:,YSD_VD%YIGPP%MP)    , ZRD    , ZRSOIL_STR    , &
    & PSURF%PSD_VD(:,YSD_VD%YIREC%MP), PSURF%PSD_VD(:,YSD_VD%YINEE%MP), & 
    ! DDH OUTPUTS
    & PDDHS%PDHTLS , PDDHS%PDHTSS , PDDHS%PDHTTS , PDDHS%PDHTIS, &
    & ZDHCO2S, SURFL%ZDHVEGS)
ELSE
  CALL VDFOUTER (CLCONF,&
    & KDIM%KIDIA  , KDIM%KFDIA  , KDIM%KLON   , KDIM%KLEV   , KDIM%KLEVS  , KDIM%KTILES , IKVTYPES, &
    & GEMSL%ITRAC  , KDIM%KLEVSN , KDIM%KLEVI  , KDIM%KDHVTLS, KDIM%KDHFTLS, KDIM%KDHVTSS, KDIM%KDHFTSS, &
    & KDIM%KDHVTTS, KDIM%KDHFTTS, KDIM%KDHVTIS, KDIM%KDHFTIS, &
    & IKDHVCO2S,IKDHFCO2S,IKDHVVEGS,IKDHFVEGS,&
    & TSPHY  , PSURF%ITVL   , PSURF%ITVH   , IDUMVDF, PSURF%PCVL   , PSURF%PCVH   , &
    & PSURF%PLAIL  , PSURF%PLAIH  , PSURF%PSP_SG(:,YSP_SG%YF%MP9),PSURF%PSP_SG(:,YSP_SG%YR%MP9), PAUX%PMU0 , SURFL%ZHSDFOR, &
    !  & ZR0VT  , &
    & state%u     , state%v     , state%T     , state%q     , &
    & state%cld(:,:,NCLDQL) , state%cld(:,:,NCLDQI) , state%a , GEMSL%ZCEN   , &
    & PAUX%PAPRS  , PAUX%PAPRSF , PAUX%PGEOM1 , PAUX%PGEOMH , PAUX%PGELAT , PSURF%PSP_RR(:,YSP_RR%YT%MP9) , &
    & PSURF%PSP_SB(:,:,YSP_SB%YT%MP9) , PSURF%PSP_SB(:,:,YSP_SB%YQ%MP9)   , &
    & FLUX%PFRSO(:,KDIM%KLEV)   , FLUX%PFRTH(:,KDIM%KLEV)   , PSURF%PEMIS  , PRAD%PHRLW  , PRAD%PHRSW  , &
    & PSURF%PSP_SG(:,YSP_SG%YT%MP9)    , PSURF%PSP_SB(:,:,YSP_SB%YTL%MP9) , &
    & PSURF%PSP_SL(:,YSP_SL%YLICD%MP9) , PSURF%PSP_SL(:,YSP_SL%YLICT%MP9) , &
    & PSURF%PSP_SL(:,YSP_SL%YLMLT%MP9) , &
    & PSURF%PSD_VF(:,YSD_VF%YSST%MP)   , PSURF%ISOTY  , SURFL%ZFRTI  , SURFL%ZALBTI , SURFL%ZWLMX  , &
    & PSURF%PSD_WS(:,YSD_WS%YCHAR%MP)  , PSURF%PSD_VF(:,YSD_VF%YUCUR%MP), PSURF%PSD_VF(:,YSD_VF%YVCUR%MP), &
    & PSURF%PSD_WS(:,YSD_WS%YUSTOKES%MP),PSURF%PSD_WS(:,YSD_WS%YVSTOKES%MP), &
    & AUXL%ZTSKRAD, GEMSL%ZCFLX  , AUXL%ZSOTEU , AUXL%ZSOTEV , AUXL%ZSOBETA, &
    & SURFL%ZTHKICE, SURFL%ZSNTICE, &
    & LNEMOLIMTHK, &
    ! OUTPUT
    & GEMSL%ZAZ0M  , GEMSL%ZAZ0H  , &
    & PDIAG%PVDIS  , PDIAG%PVDISG, PERTL%ZDISSGW, FLUX%PFTLHEV, FLUX%PFTLHSB, FLUX%PFWSB  , ZVAR , &
    & PSURF%PSD_VD(:,YSD_VD%Y10U%MP)  , PSURF%PSD_VD(:,YSD_VD%Y10V%MP )  , PSURF%PSD_VD(:,YSD_VD%Y2T%MP)  , &
    & PSURF%PSD_VD(:,YSD_VD%Y2D%MP)  , PSURF%PQCFL  , ZZINV  , PSURF%PSD_VD(:,YSD_VD%YBLH%MP)   , &
    & PSURF%PSD_VD(:,YSD_VD%Y10NU%MP) , PSURF%PSD_VD(:,YSD_VD%Y10NV%MP) , PSURF%PSD_VD(:,YSD_VD%YZUST%MP) , &
    & SURFL%ZFRSOTI, SURFL%ZEVAPSNW , ZEVAPMU , PDIAG%PI10FG  , PDIAG%IPBLTYPE, &
    ! Input tendencies
    & tendency%T, tendency%q, tendency%cld(:,:,NCLDQL), tendency%cld(:,:,NCLDQI), &
    & tendency%a, tendency%u, tendency%v, &
    ! OUTPUT TENDENDCIES
    & tendency_loc%T, tendency_loc%q, tendency_loc%cld(:,:,NCLDQL), tendency_loc%cld(:,:,NCLDQI), &
    &   tendency_loc%a, tendency_loc%u, tendency_loc%v, &
    & GEMSL%ZTENC  , PSURF%PTLE1  , &
    ! UPDATED FIELDS FOR TILES
    & PSURF%PUSTRTI, PSURF%PVSTRTI, PSURF%PAHFSTI, PSURF%PEVAPTI, PSURF%PTSKTI , &
    & SURFL%ZAHFTRTI, &
    !-UPDATED FIELDS FOR VEGETATION TYPES
    & SURFL%ZANDAYVT,SURFL%ZANFMVT,&
    ! FLUX OUTPUTS
    & FLUX%PDIFTS , FLUX%PDIFTQ , FLUX%PDIFTL , FLUX%PDIFTI , FLUX%PSTRTU , FLUX%PSTRTV , FLUX%PTOFDU , FLUX%PTOFDV , &
    & FLUX%PSTRDU , FLUX%PSTRDV , PDIAG%Pkh_vdf, &
    & ZAN    , PSURF%PSD_VD(:,YSD_VD%YIGPP%MP)    , ZRD    , ZRSOIL_STR    , &
    & PSURF%PSD_VD(:,YSD_VD%YIREC%MP), PSURF%PSD_VD(:,YSD_VD%YINEE%MP), & 
    ! DDH OUTPUTS
    & PDDHS%PDHTLS , PDDHS%PDHTSS , PDDHS%PDHTTS , PDDHS%PDHTIS, &
    & ZDHCO2S, SURFL%ZDHVEGS, &
    & PCGPP=PSURF%PSD_VF(:,YSD_VF%YCGPP%MP),PCREC=PSURF%PSD_VF(:,YSD_VF%YCREC%MP))
ENDIF

! turn off shallow convection for PBL stratocumulus (used by full convection)
DO JL=KDIM%KIDIA,KDIM%KFDIA
  IF ( PDIAG%IPBLTYPE(JL) == 2 ) THEN
    LLKEYS%LLSHCV(JL) = .FALSE.
  ELSE
    LLKEYS%LLSHCV(JL) = .TRUE.
  ENDIF 
ENDDO


!   Diagnostics using local arrays
IF(LBUD23) THEN
  PSURF%PSD_XA(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,12)=PSURF%PSD_XA(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,12) &
   &                     +PERTL%ZDISSGW(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV)*ZRCPD
  DO JL=KDIM%KIDIA,KDIM%KFDIA
    PSURF%PSD_XA(JL,7,25) = ZZINV(JL)
    PSURF%PSD_XA(JL,8,25) = PDIAG%IPBLTYPE(JL)
    SELECT CASE (PDIAG%IPBLTYPE(JL))
    CASE (0)
    PSURF%PSD_XA(JL,9,25) = PSURF%PSD_XA(JL,9,25) + 1.0
    CASE (1)
    PSURF%PSD_XA(JL,10,25) = PSURF%PSD_XA(JL,10,25) + 1.0
    CASE (2)
    PSURF%PSD_XA(JL,11,25) = PSURF%PSD_XA(JL,11,25) + 1.0
    CASE (3)
    PSURF%PSD_XA(JL,12,25) = PSURF%PSD_XA(JL,12,25) + 1.0
    END SELECT
  ENDDO
ENDIF

! surface flux of u,v momentum due to gwd 
DO JL=KDIM%KIDIA,KDIM%KFDIA
  PDIAG%PUSTRG(JL)=FLUX%PSTRDU(JL,KDIM%KLEV)
  PDIAG%PVSTRG(JL)=FLUX%PSTRDV(JL,KDIM%KLEV)
ENDDO

! Put ZEVAPMU (potential evaporation) into new field for pp
DO JL=KDIM%KIDIA,KDIM%KFDIA
  IF (PSURF%PSD_VF(JL,YSD_VF%YLSM%MP) > 0.5_JPRB) THEN
    PSURF%PEVAPMU(JL) = ZEVAPMU(JL)
  ELSE
    PSURF%PEVAPMU(JL) = 0.0_JPRB
  ENDIF
ENDDO

! Put ZEVAPMU (potential evaporation) into new field for pp

!DO JL=KDIM%KIDIA,KDIM%KFDIA
!  IF (PSURF%PSD_VF(JL,YSD_VF%YLSM%MP) > 0.5_JPRB) THEN
!     New_field = ZEVAPMU(JL)
!  ELSE
!     New_field = 0.0_JPRB
!  ENDIF
!ENDDO

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TURBULENCE_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE TURBULENCE_LAYER
