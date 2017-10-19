SUBROUTINE OBSOP_CONV(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,YDGP5,VARNOS_TO_PROCESS,LDSCREEN,&
  & LDFINAL,YDSET,PHOFX,YDVARBC,YDVARBC_EXTRA_PRED,YDGP_TL,YDGP_AD)

! Observation operator for most "conventional" data (roughly, anything observing a simple
! geophysical equivalent of the model state for which PPNEW can be used). So this
! does include a few satellite types like SCATT and SATOB.

!**   MODIFICATIONS
!     -------------

! A. Geer          01 Oct 2015  FIRST VERSION: code moved out of old "hop"
! T. Montmerle     04 Nov 2015 : add calls to TL/AD
! C. Payan         03 Dec 2015 : TL/AD updates (calls to ppnew)
! P. Lean          19 Sep 2015 Make use of new odb interface features
  
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LECMWF, LCANARI, NCONF
USE YOMCST   , ONLY : RG
USE YOMOBS   , ONLY : LCAPACH, LMFSCREEN, LCACHMT, LSCATT_NEUTRAL
USE VARNO_MODULE  , ONLY : NVNUMAX
USE YOMCOSJO , ONLY : LQSCATT  
USE YOMCOCTP , ONLY : NAIREP, NSATOB, NTEMP, NPILOT, NSCATT,&
 & NSYNOP, NDRIBU, NPAOB, NISAC
USE YOMDB
USE YOMANCS  , ONLY : RMDI
USE YOMSATS  , ONLY : SATOBGRP_TABLE
USE ENKF_MIX , ONLY : LENKF
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH
USE VARNO_MODULE, ONLY : VARNO
USE INTDYN_MOD,ONLY : YYTXYB
USE VARBC_CLASS, ONLY : CLASS_VARBC
USE ODB_INTERFACE, ONLY: AVIEW
USE VARBC_PRED, ONLY : TYPE_VARBC_PRED
USE OBSOP_SETS, ONLY: TYPE_SET_INFO
USE YOMDPHY  , ONLY : YRDPHY

!     -------------------------------------------------------------------------

IMPLICIT NONE

TYPE(AVIEW), INTENT(INOUT)      :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
TYPE(TYPE_GOM_PLUS), INTENT(IN) :: YDGP5     ! Model variables at observation locations
INTEGER(KIND=JPIM), INTENT(INOUT) :: VARNOS_TO_PROCESS(:,:)
LOGICAL,             INTENT(IN) :: LDSCREEN  ! Indicates that one-off screening and other preparations 
LOGICAL,             INTENT(IN) :: LDFINAL   ! Indicates a final analysis traj  
TYPE(TYPE_SET_INFO) ,INTENT(IN) :: YDSET  
REAL(KIND=JPRB),  INTENT(INOUT) :: PHOFX(YDGP5%NDLEN,YDSET%MXBDY)
TYPE(CLASS_VARBC), INTENT(IN)   :: YDVARBC
TYPE(TYPE_VARBC_PRED), INTENT(OUT) :: YDVARBC_EXTRA_PRED
TYPE(TYPE_GOM_PLUS), INTENT(IN), OPTIONAL    :: YDGP_TL   ! model variables - TL
TYPE(TYPE_GOM_PLUS), INTENT(INOUT), OPTIONAL :: YDGP_AD   ! model variables - adjoint

!   ZINTH   :   Interpolation height
!   ZINTHUV :   Interpolation height, for surface wind data
!   ZOROGOB :   Elevation*RG of observation
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN) :: ZINTHUV,ZOROGOB,ZCMALT
REAL(KIND=JPRB), ALLOCATABLE :: ZINTH(:,:)

!   ZVERTP  : Vertical position of obs datum (Pressure/Height/Channel)
!   ZVERTP_L: Vertical position of obs datum (Lower level)
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN,YDSET%MXBDY) :: ZVERTP,ZVERTP_L

!   IPNLV   : Pointer to locations in PHOFX
INTEGER(KIND=JPIM), DIMENSION(YDGP5%NDLEN,YDSET%MXBDY) :: IPNLV

!   ICMBDY  :  Number of data entries in each report in this KSET
!   ICOUNT  :  Number of data per obs, for call to PP-routines
INTEGER(KIND=JPIM), DIMENSION(YDGP5%NDLEN) :: ICMBDY,ICOUNT

REAL(KIND=JPRB), ALLOCATABLE :: ZXPP(:,:,:),ZVPOBS(:,:),ZVPOBS_L(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZXPP5(:,:,:)

!   ZUV  : U and V on model or RTTOV pressure levels
!   ZW   : Weights used for mean layer winds
!   ZTAU : Transmittances on RTTOV pressure levels
REAL(KIND=JPRB), ALLOCATABLE :: ZUV(:,:,:), ZW(:,:), ZTAU(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZUV5(:,:,:), ZW5(:,:)

CHARACTER (LEN = 10)  ::  CLV
INTEGER(KIND=JPIM) :: IVARL,IP
INTEGER(KIND=JPIM) :: IMXBDY,IBODY,IMXCOUNT,IBDY,IDF

INTEGER(KIND=JPIM) :: JOBS,JBODY,JVNM,JNLV
REAL(KIND=JPRB) :: Z500HPA,ZLAYL(2),ZSPEED5
REAL(KIND=JPRB) :: ZDEP1,ZDEP2,ZDEP3,ZDEP4,ZJ1,ZJ2,ZJ1P,ZJ2P,ZJ
REAL(KIND=JPRB) :: ZDPU,ZDPV,ZDJ1U,ZDJ1V,ZDJ2U,ZDJ2V
REAL(KIND=JPRB) :: ZHLS,ZAZIM,ZSIN_AZIM,ZCOS_AZIM
LOGICAL :: LLAPACH,LL_LAYER,LL_WIND, LL_HLS, &
 & LL_SFC_OP,LL_SPEED,LL_MEAN_UV,&
 & LL_AIREP, LL_NONLINEAR

LOGICAL :: LLFIRST_AIREP
LOGICAL :: LLTL, LLAD, LLDIRECT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "append_num.h"
#include "abortdb.h"
#include "abor1.intfb.h"
!#include "calver.intfb.h"
#include "hinth.intfb.h"
#include "hqscatt.intfb.h"
#include "meanuv_average.intfb.h"
#include "meanuv_averagetl.intfb.h"
#include "meanuv_averagead.intfb.h"
#include "meanuv_weights.intfb.h"
#include "meanuv_weightstl.intfb.h"
#include "meanuv_weightsad.intfb.h"
#include "ppobsac.intfb.h"
#include "ppobsacad.intfb.h"
#include "ppobsactl.intfb.h"
#include "ppobsap.intfb.h"
#include "ppnew.intfb.h"
#include "ppobsn.intfb.h"
#include "map_varno_to_nvar.intfb.h"
#include "obsop_varno_subset.intfb.h"
#include "hretr_conv.intfb.h"

!     -------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('OBSOP_CONV',0,ZHOOK_HANDLE)

LLTL=PRESENT(YDGP_TL)
LLAD=PRESENT(YDGP_AD)
LLDIRECT=.NOT.(LLTL.OR.LLAD)

! Once-only preparations and screening
IF(LDSCREEN) CALL HRETR_CONV(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,YDSET,YDGP5)

Z500HPA=50000._JPRB

! Flags
LLAPACH=LCAPACH .AND. (YDSET%OBSTYPE == NTEMP .OR. YDSET%OBSTYPE == NPILOT)
LL_AIREP = YDSET%OBSTYPE == NAIREP
LL_SFC_OP=ANY(YDSET%OBSTYPE == (/NSYNOP,NDRIBU,NTEMP,NPILOT,NPAOB,NSCATT/))

IF(YDSET%OBSTYPE == NSATOB) THEN
  LL_MEAN_UV  = TRIM(SATOBGRP_TABLE(YDSET%GROUP)%OBS_OPER) == 'Gauss average'&
    & .OR.TRIM(SATOBGRP_TABLE(YDSET%GROUP)%OBS_OPER) == 'Boxcar average'
ELSE
  LL_MEAN_UV = .FALSE.
ENDIF

! Orography
DO JOBS = 1,YDGP5%NDLEN
  ICMBDY(JOBS)=ROBODY%MLNKH2B(JOBS+1)-ROBODY%MLNKH2B(JOBS)
ENDDO

IMXBDY=MAXVAL(ICMBDY)

ZCMALT  = ROBHDR%GET_COLUMN_REAL("stalt@hdr")
ZOROGOB = ZCMALT * RG
WHERE (ZCMALT == RMDI .OR. ABS(ZCMALT) >  10000._JPRB) ZOROGOB = RMDI

! Extract vertical positions i.e. pressure/height/channel
! (ZVERTP) These will
! constitude the 'request' for PP-calculations, later.
IPNLV(:,1:IMXBDY)=0
ZVERTP(:,1:IMXBDY)=RMDI
ZVERTP_L(:,1:IMXBDY)=RMDI

CALL ROBODY%FILL_2D_ARRAY(ZVERTP,"vertco_reference_1@body",RMDI=RMDI)
CALL ROBODY%FILL_2D_ARRAY(ZVERTP_L,"vertco_reference_2@body",RMDI=RMDI)

!* Some problematic observations are ignored by setting VARNOS_TO_PROCESS=0

IF (LLDIRECT) THEN

  DO JBODY=1,IMXBDY
    DO JOBS = 1,YDGP5%NDLEN

      IF(JBODY > ICMBDY(JOBS)) CYCLE

      IF (.NOT.LCANARI.AND.VARNOS_TO_PROCESS(JOBS,JBODY)==VARNO%SFALL) VARNOS_TO_PROCESS(JOBS,JBODY)=0

      ! Missing vertical position
      IF(ZVERTP(JOBS,JBODY) == RMDI) VARNOS_TO_PROCESS(JOBS,JBODY)=0
      IF(ZVERTP(JOBS,JBODY) <= 0. .AND. VARNOS_TO_PROCESS(JOBS,JBODY) /= VARNO%PS)&
        & VARNOS_TO_PROCESS(JOBS,JBODY)=0

      ! Missing lower vertical position
      IF(YDSET%OBSTYPE /= NISAC) THEN
        IF(VARNOS_TO_PROCESS(JOBS,JBODY) == VARNO%DZ .OR.&
          & VARNOS_TO_PROCESS(JOBS,JBODY) == VARNO%RHLAY .OR.&
          & VARNOS_TO_PROCESS(JOBS,JBODY) == VARNO%O3LAY) THEN
          IF(ZVERTP_L(JOBS,JBODY) == RMDI .OR. ZVERTP_L(JOBS,JBODY) <= 0.)&
            & VARNOS_TO_PROCESS(JOBS,JBODY)=0
        ENDIF
      ENDIF

      ! Discard thickness data above model's top
      IF(VARNOS_TO_PROCESS(JOBS,JBODY) == VARNO%DZ .AND.&
        & ZVERTP(JOBS,JBODY) < YDGP5%PRESF(JOBS,1,IH)) VARNOS_TO_PROCESS(JOBS,JBODY)=0
    ENDDO

    ! SCAT require at least two ambiguous winds
    IF( .NOT. LENKF) THEN
      IF(YDSET%OBSTYPE == NSCATT)&
        & WHERE(ICMBDY < 4) VARNOS_TO_PROCESS(:,JBODY)=0
    ENDIF

    ! To reproduce current operations we must not compute
    ! R/S T2m departures, not to affect 'Combined flagging'
    IF (LECMWF) THEN
      IF(YDSET%OBSTYPE == NTEMP)&
        & WHERE(VARNOS_TO_PROCESS(:,JBODY) == VARNO%T2M) VARNOS_TO_PROCESS(:,JBODY)=0
    ELSEIF(NCONF == 131) THEN
      IF(YDSET%OBSTYPE == NTEMP .OR. YDSET%OBSTYPE == NPILOT)&
        & WHERE(VARNOS_TO_PROCESS(:,JBODY) == VARNO%RH2M .OR.&
        & VARNOS_TO_PROCESS(:,JBODY) == VARNO%T2M) VARNOS_TO_PROCESS(:,JBODY)=0
    ENDIF

    ! Discard ambiguous winds in CANARI
    IF (LCANARI) THEN
      WHERE(&
        & VARNOS_TO_PROCESS(:,JBODY) == VARNO%SCATV .OR.&
        & VARNOS_TO_PROCESS(:,JBODY) == VARNO%SCATU) VARNOS_TO_PROCESS(:,JBODY)=0
    ENDIF

  ENDDO

ELSEIF (LLTL) THEN

  DO JBODY=1,IMXBDY
    DO JOBS = 1,YDGP5%NDLEN
      IF (VARNOS_TO_PROCESS(JOBS,JBODY)==VARNO%SDEPTH .OR. &
        & VARNOS_TO_PROCESS(JOBS,JBODY)==VARNO%SFALL .OR. &
        & VARNOS_TO_PROCESS(JOBS,JBODY)==VARNO%RR) VARNOS_TO_PROCESS(JOBS,JBODY)=0
    ENDDO
  ENDDO

ENDIF


!* Surface wind data : Find interpolation heights

IF(LL_SFC_OP) CALL HINTH(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
  & YDGP5%NDLEN,YDGP5%NDLEN,YDSET%MXBDY,IMXBDY,ICMBDY,YDSET%OBSTYPE,&
  & YDGP5%APHI(:,YDGP5%NFLEVG,IH),ZINTHUV,VARNOS_TO_PROCESS)

!* Quadratic SCATT cost function requires that one of the two
!   ambiguous winds is chosen a priori.
!   Use the one closest to the high resolution trajectory.

IF(YDSET%OBSTYPE == NSCATT) THEN
  IF(LQSCATT .AND. .NOT.LDFINAL) THEN

    CALL HQSCATT(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
      & YDGP5%NDLEN,YDGP5%NDLEN,YDSET%MXBDY,IMXBDY,ICMBDY,YDSET%OBSTYPE,VARNOS_TO_PROCESS)

  ELSEIF(LLAD) THEN

    IP=4
    !OCL NOVREC
    DO JOBS=1,YDGP5%NDLEN
      IF(ICMBDY(JOBS) < 4) CYCLE
      IBODY = ROBODY%MLNKH2B(JOBS)

      ZDEP1=ROBODY%DATA(IBODY  ,ROBODY%AN_DEPAR_AT_BODY)/ROBODY%DATA(IBODY  ,ROBODY%FINAL_OBS_ERROR_AT_ERRSTAT)
      ZDEP2=ROBODY%DATA(IBODY+1,ROBODY%AN_DEPAR_AT_BODY)/ROBODY%DATA(IBODY+1,ROBODY%FINAL_OBS_ERROR_AT_ERRSTAT)
      ZDEP3=ROBODY%DATA(IBODY+2,ROBODY%AN_DEPAR_AT_BODY)/ROBODY%DATA(IBODY+2,ROBODY%FINAL_OBS_ERROR_AT_ERRSTAT)
      ZDEP4=ROBODY%DATA(IBODY+3,ROBODY%AN_DEPAR_AT_BODY)/ROBODY%DATA(IBODY+3,ROBODY%FINAL_OBS_ERROR_AT_ERRSTAT)
      ZJ1 = ZDEP1**2 + ZDEP2**2
      ZJ2 = ZDEP3**2 + ZDEP4**2
      ZJ1P= ZJ1**IP
      ZJ2P= ZJ2**IP
      ZJ=((ZJ1P*ZJ2P)/(ZJ1P+ZJ2P))

      ZDJ1U=ZJ1**(IP-1)*PHOFX(JOBS,1)
      ZDJ1V=ZJ1**(IP-1)*PHOFX(JOBS,2)
      ZDJ2U=ZJ2**(IP-1)*PHOFX(JOBS,3)
      ZDJ2V=ZJ2**(IP-1)*PHOFX(JOBS,4)

      ZDPU=( (ZDJ1U*ZJ2P+ZJ1P*ZDJ2U)*(ZJ1P+ZJ2P)-(&
        & ZDJ1U+ZDJ2U)*(ZJ1P*ZJ2P) )/((ZJ1P+ZJ2P)**2)
      ZDPV=( (ZDJ1V*ZJ2P+ZJ1P*ZDJ2V)*(ZJ1P+ZJ2P)-(&
        & ZDJ1V+ZDJ2V)*(ZJ1P*ZJ2P) )/((ZJ1P+ZJ2P)**2)
      PHOFX(JOBS,1) = ZJ**((1.0_JPRB-IP)/IP) * ZDPU
      PHOFX(JOBS,2) = ZJ**((1.0_JPRB-IP)/IP) * ZDPV
      ! -- These will not be used
      PHOFX(JOBS,3) = 0.0_JPRB
      PHOFX(JOBS,4) = 0.0_JPRB
      VARNOS_TO_PROCESS(JOBS,3) = 0
      VARNOS_TO_PROCESS(JOBS,4) = 0
    ENDDO

  ENDIF
ENDIF


!* loop on VARNOs
LLFIRST_AIREP=.TRUE.
DO JVNM=1,NVNUMAX

  CALL MAP_VARNO_TO_NVAR(JVNM,CLV,IVARL)
  CALL OBSOP_VARNO_SUBSET(VARNOS_TO_PROCESS,YDGP5%NDLEN,IMXBDY,JVNM,ICOUNT,IMXCOUNT,IPNLV)
  IF(IMXCOUNT == 0) CYCLE

  IF(JVNM==VARNO%V .OR. JVNM==VARNO%V10M) CYCLE
!F.S add the following line because otherwise we erase the work done by obsop_radar
!in hop.F90 (RMDI is put into PHOFX)
  IF(JVNM==VARNO%DOPP .OR. JVNM==VARNO%REFL) CYCLE
  IF (.NOT.LLDIRECT .AND. JVNM==VARNO%SCATV) CYCLE

  LL_WIND = JVNM==VARNO%U   .OR. JVNM==VARNO%U10M .OR. JVNM==VARNO%SCATU
  LL_SPEED= JVNM==VARNO%FF  .OR. JVNM==VARNO%SCATWS
!CP ll_speed definition (and name) misleading as only surface speed is treated in practice
!CP  or something that I do not understand if altitude
  LL_NONLINEAR = JVNM==VARNO%RH2M .OR. LL_SPEED
  LL_HLS = JVNM==VARNO%LOS

  ! Identify and deal with layer quantities
  ! AJGDB extracted from hvnmtlt.F90; may need tidying later:
  LL_LAYER = ( JVNM == VARNO%DZ    .OR. JVNM == VARNO%PWC .OR.&
             & JVNM == VARNO%RHLAY .OR. JVNM == VARNO%O3LAY )
  IF(LL_LAYER) THEN
    IF (JVNM == VARNO%RHLAY) THEN
      ZLAYL(1:2)=(/0.5_JPRB,0.5_JPRB/)
    ELSEIF(JVNM == VARNO%DZ) THEN
      ZLAYL(1:2)=(/1.0_JPRB,-1.0_JPRB/)
    ELSE
      ZLAYL(1:2)=(/-1.0_JPRB,1.0_JPRB/)
    ENDIF
  ENDIF

  ! Arrays to hold PP-values (ZXPP) and contracted lists of
  ! vertical positions (ZVPOBS, ZVPOBS_L)
  IDF=2
  ALLOCATE(ZXPP(YDGP5%NDLEN,IMXCOUNT,IDF))
  IF(.NOT.LLAD)THEN
    ZXPP=RMDI
  ELSE
    ZXPP=0.0_JPRB
  ENDIF
  ALLOCATE(ZINTH(YDGP5%NDLEN,IMXCOUNT))
  ALLOCATE(ZVPOBS(YDGP5%NDLEN,IMXCOUNT))
  ALLOCATE(ZVPOBS_L(YDGP5%NDLEN,IMXCOUNT))
  ZVPOBS(:,:)=Z500HPA
  ZVPOBS_L(:,:)=Z500HPA

  IF (.NOT.LLDIRECT) THEN
    ALLOCATE(ZXPP5(YDGP5%NDLEN,IMXCOUNT,IDF))
    ZXPP5=RMDI
  ENDIF

  DO JNLV=1,IMXCOUNT
    DO JOBS=1,YDGP5%NDLEN
      IF(JNLV <= ICOUNT(JOBS)) THEN
        IBDY=IPNLV(JOBS,JNLV)
        ZVPOBS(JOBS,JNLV)=ZVERTP(JOBS,IBDY)
        ZVPOBS_L(JOBS,JNLV)=ZVERTP_L(JOBS,IBDY)
      ENDIF
    ENDDO
  ENDDO

  !* AD preliminary computations
  IF (LLAD) THEN

    !  Some non-linear AD operators require PP5
    IF(LL_NONLINEAR) THEN
      IF(LL_WIND .OR. LL_SPEED) THEN
        DO JNLV=1,IMXCOUNT
          ZINTH(:,JNLV) = ZINTHUV(:)
        ENDDO
      ELSE
        ZINTH(:,:) =2.0_JPRB*RG
      ENDIF
      IF(LCACHMT) THEN
        CALL PPOBSAC &
          &(YDGP5,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,CLV,ZINTH(:,1),YDSET%OBSTYPE,&
          & ICOUNT,YDGP5%NFLEVG,ZOROGOB,YDGP5%OROG(:,IH),YDGP5%PRESH(:,:,IH),&
          & YDGP5%PRESF(:,:,IH),YDGP5%GEOPH(:,:,IH),YDGP5%GEOPF(:,:,IH),&
          & YDGP5%CP(:,:,IH),YDGP5%RF(:,:,IH),YDGP5%UF(:,:,IH),YDGP5%VF(:,:,IH),&
          & YDGP5%TF(:,:,IH),YDGP5%QF(:,:,IH),YDGP5%TS(:,IH),YDGP5%SST(:,IH),&
          & YDGP5%WS(:,IH),YDGP5%VEG(:,IH),YDGP5%SN(:,IH),YDGP5%LS(:,IH),YDGP5%Z0(:,IH),&
          & IDF,ZXPP5)
      ENDIF
    ENDIF

    ! Transfer PHOFX to their PP-values location
    ! Design note: "if" tests are knowingly kept inside this loop to preserve readability/maintainability
    DO JNLV=1,IMXCOUNT
      DO JOBS=1,YDGP5%NDLEN
        IF(JNLV > ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)

        IF(LL_WIND.OR.LL_SPEED) THEN !CP ll_speed case added: for tranferring phofx towards ppnew
          ZXPP(JOBS,JNLV,1) = PHOFX(JOBS,IBDY)
          ZXPP(JOBS,JNLV,2) = PHOFX(JOBS,IBDY+1)
        ELSEIF(LL_HLS) THEN
          ! Horizontal line-of-sight wind operator adjoint
          ! Used for Aeolus Doppler Wind Lidar
          ZAZIM=SATHDR%DATA(JOBS,SATHDR%AZIMUTH_AT_SAT)
          ZSIN_AZIM=SIN(ZAZIM)
          ZCOS_AZIM=COS(ZAZIM)
          ZXPP(JOBS,JNLV,1) = -PHOFX(JOBS,IBDY)*ZSIN_AZIM
          ZXPP(JOBS,JNLV,2) = -PHOFX(JOBS,IBDY)*ZCOS_AZIM
        ELSEIF(LL_LAYER) THEN
          ZXPP(JOBS,JNLV,1) = ZLAYL(1)*PHOFX(JOBS,IBDY)
          ZXPP(JOBS,JNLV,2) = ZLAYL(2)*PHOFX(JOBS,IBDY)
          PHOFX(JOBS,IBDY)=0.0_JPRB
        ELSE
          ZXPP (JOBS,JNLV,1) = PHOFX(JOBS,IBDY)
        ENDIF

      ENDDO
    ENDDO

  ENDIF !end LLAD (preliminary computations)

  !*  Upper air operators

  IF( (JVNM==VARNO%U .AND. .NOT.LL_MEAN_UV)  .OR.&
    & JVNM==VARNO%LOS.OR.&
    & JVNM==VARNO%T  .OR. JVNM==VARNO%RH  .OR. (&
    & JVNM==VARNO%FF .AND. YDSET%OBSTYPE /= NSCATT) .OR.&
    & JVNM==VARNO%RHLAY .OR. JVNM==VARNO%PWC.OR. JVNM==VARNO%Q  .OR.&
    & JVNM==VARNO%Z  .OR. JVNM==VARNO%DZ .OR. JVNM==VARNO%O3LAY.OR.&
    & JVNM==VARNO%SATCL ) THEN

    IF (.NOT.(LLDIRECT.AND.LLAPACH)) THEN
      CALL PPNEW(YDGP5,ZVPOBS,ICOUNT,ZXPP,CDPAR=CLV,YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)
      IF(LL_LAYER) CALL PPNEW(YDGP5,ZVPOBS_L,ICOUNT,ZXPP(:,:,2:2),CDPAR=CLV,YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)

    ELSE
      CALL PPOBSAP(YDGP5,ROBODY,YDSET%MXBDY,IMXCOUNT,IPNLV,CLV,ICOUNT,ZVPOBS,ZOROGOB,IDF,ZXPP)
    ENDIF

    ! Special extra predictors for VarBC
    IF(.NOT.LLAD .AND. LL_AIREP .AND. LLFIRST_AIREP) THEN

      CALL YDVARBC_EXTRA_PRED%SETUP(YDGP5%NDLEN,(/YDVARBC_EXTRA_PRED%DPDT/))
      DO JOBS = 1,YDGP5%NDLEN
        YDVARBC_EXTRA_PRED%VALUE(JOBS,1) = ROBSU%DATA(JOBS,ROBSU%FLIGHT_DP_O_DT_AT_CONV)
      ENDDO

      LLFIRST_AIREP=.FALSE.

    ENDIF

  !*  Surface operators

  ELSEIF((JVNM==VARNO%U10M .OR. JVNM==VARNO%SCATU) .OR. JVNM==VARNO%T2M .OR.&
    & JVNM==VARNO%RH2M .OR.&
    & JVNM==VARNO%SCATWS .OR. JVNM==VARNO%TS .OR. (&
    & JVNM==VARNO%FF  .AND. YDSET%OBSTYPE == NSCATT)) THEN

    ! Hack to get scatterometer windspeeds treated right
    IF(JVNM==VARNO%FF) CLV='FFS'

    IF(LL_WIND .OR. LL_SPEED) THEN
      DO JNLV=1,IMXCOUNT
        ZINTH(:,JNLV) = ZINTHUV(:)
      ENDDO
    ELSE
      ZINTH(:,:) =2.0_JPRB*RG
    ENDIF

    ! AJGDB ...maybe:
    IF(.NOT.LL_SFC_OP) CALL ABOR1('OBSOP_CONV requires LL_SFC_OP=.T. to run PPNEW here')
    
    !* Thib : to be removed asap
!    IF (.NOT.LLDIRECT.AND.LCACHMT) &
!      & CALL ABOR1('OBSOP_CONV for surf obs with LCACHMT: YDSURF and YDGOM in PPOBOSACTL/AD must be avoided')

    IF(.NOT.LCACHMT) THEN
    
      CALL PPNEW(YDGP5,ZINTH,ICOUNT,ZXPP,CDPAR=CLV,&
        & LDNEUTRAL=(YDSET%OBSTYPE == NSCATT .AND. LSCATT_NEUTRAL), &
        & LDRELCURR=(YDSET%OBSTYPE == NSCATT),&
        & YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)
          
      IF(LLTL .AND. YDSET%OBSTYPE == NSCATT .AND. .NOT.LQSCATT)&
        & ZXPP(:,2,1:2)=ZXPP(:,1,1:2)      ! U/V-comp, 2nd ambig wind
                              
    ELSE
      IF (LLDIRECT) THEN

       IF (YRDPHY%LDIRCLSMOD) THEN
         CALL PPOBSAC(YDGP5,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,CLV,ZINTH(:,1),YDSET%OBSTYPE,ICOUNT,YDGP5%NFLEVG,&
          & ZOROGOB,YDGP5%OROG(:,IH),YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%GEOPH(:,:,IH),YDGP5%GEOPF(:,:,IH),&
          & YDGP5%CP(:,:,IH),YDGP5%RF(:,:,IH),YDGP5%UF(:,:,IH),YDGP5%VF(:,:,IH),YDGP5%TF(:,:,IH),YDGP5%QF(:,:,IH),&
          & YDGP5%TS(:,IH),YDGP5%SST(:,IH),YDGP5%WS(:,IH),YDGP5%VEG(:,IH),YDGP5%SN(:,IH),YDGP5%LS(:,IH),&
          & YDGP5%Z0(:,IH),IDF,ZXPP,YDGP5%TCLS(:,IH),YDGP5%HUCLS(:,IH),YDGP5%UCLS(:,IH),YDGP5%VCLS(:,IH),&
          & YDGP5%NUCLS(:,IH),YDGP5%NVCLS(:,IH))

       ELSE
         CALL PPOBSAC(YDGP5,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,CLV,ZINTH(:,1),YDSET%OBSTYPE,ICOUNT,YDGP5%NFLEVG,&
          & ZOROGOB,YDGP5%OROG(:,IH),YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%GEOPH(:,:,IH),YDGP5%GEOPF(:,:,IH),&
          & YDGP5%CP(:,:,IH),YDGP5%RF(:,:,IH),YDGP5%UF(:,:,IH),YDGP5%VF(:,:,IH),YDGP5%TF(:,:,IH),YDGP5%QF(:,:,IH),&
          & YDGP5%TS(:,IH),YDGP5%SST(:,IH),YDGP5%WS(:,IH),YDGP5%VEG(:,IH),YDGP5%SN(:,IH),YDGP5%LS(:,IH),&
          & YDGP5%Z0(:,IH),IDF,ZXPP)

       ENDIF

      ELSEIF (LLTL) THEN

        IF(LL_NONLINEAR) CALL PPOBSAC(YDGP5,YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,&
          & CLV,ZINTH(:,1),YDSET%OBSTYPE,ICOUNT,YDGP5%NFLEVG,ZOROGOB,&
          & YDGP5%OROG(:,IH),YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%GEOPH(:,:,IH),&
          & YDGP5%GEOPF(:,:,IH),YDGP5%CP(:,:,IH),YDGP5%RF(:,:,IH),YDGP5%UF(:,:,IH),&
          & YDGP5%VF(:,:,IH),YDGP5%TF(:,:,IH),YDGP5%QF(:,:,IH),&
          & YDGP5%TS(:,IH),YDGP5%SST(:,IH),YDGP5%WS(:,IH),YDGP5%VEG(:,IH),YDGP5%SN(:,IH),&
          & YDGP5%LS(:,IH),YDGP5%Z0(:,IH),IDF,ZXPP5)

       CALL PPOBSACTL(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, &
          & YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,CLV,ZINTH(:,1),&
          & YDSET%OBSTYPE,ICOUNT,YDGP5%NFLEVG,&
          & YDGP_TL%PRESH(:,:,IH),YDGP_TL%PRESF(:,:,IH),YDGP_TL%GEOPH(:,:,IH),YDGP_TL%GEOPF(:,:,IH),&
          & YDGP_TL%CP(:,:,IH),YDGP_TL%RF(:,:,IH),YDGP_TL%UF(:,1:YDGP5%NFLEVG,IH),&
          & YDGP_TL%VF(:,1:YDGP5%NFLEVG,IH),YDGP_TL%TF(:,1:YDGP5%NFLEVG,IH),YDGP_TL%QF(:,1:YDGP5%NFLEVG,IH),&
          & YDGP_TL%TS(:,IH),YDGP_TL%WS(:,IH),YDGP_TL%SN(:,IH),YDGP_TL%Z0(:,IH),&
          & IDF,ZXPP,&
          & YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%GEOPH(:,:,IH),YDGP5%GEOPF(:,:,IH),&
          & YDGP5%CP(:,:,IH),YDGP5%RF(:,:,IH),YDGP5%UF(:,:,IH),YDGP5%VF(:,:,IH),YDGP5%TF(:,:,IH),YDGP5%QF(:,:,IH),&
          & YDGP5%TS(:,IH),YDGP5%WS(:,IH),YDGP5%VEG(:,IH),YDGP5%SN(:,IH),YDGP5%LS(:,IH),YDGP5%Z0(:,IH), &
          & ZXPP5,YDGP5%HV(:,IH),YDGP5%Z0H(:,IH),YDGP5%ARG(:,IH),YDGP5%WSI(:,IH)) 

      ELSEIF (LLAD) THEN

        CALL PPOBSACAD(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, &
          & YDSET%LNSET,YDSET%LNSET,IMXCOUNT,CLV,ZINTH(:,1),&
          & YDSET%OBSTYPE,ICOUNT,YDGP5%NFLEVG,&
          & YDGP_AD%PRESH(:,:,IH),YDGP_AD%PRESF(:,:,IH),YDGP_AD%GEOPH(:,:,IH),YDGP_AD%GEOPF(:,:,IH),&
          & YDGP_AD%CP(:,:,IH),YDGP_AD%RF(:,:,IH),YDGP_AD%UF(:,1:YDGP5%NFLEVG,IH),&
          & YDGP_AD%VF(:,1:YDGP5%NFLEVG,IH),YDGP_AD%TF(:,1:YDGP5%NFLEVG,IH),YDGP_AD%QF(:,1:YDGP5%NFLEVG,IH),&
          & YDGP_AD%TS(:,IH),YDGP_AD%WS(:,IH),YDGP_AD%SN(:,IH),YDGP_AD%Z0(:,IH),&
          & IDF,ZXPP,&
          & YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%GEOPH(:,:,IH),YDGP5%GEOPF(:,:,IH),&
          & YDGP5%CP(:,:,IH),YDGP5%RF(:,:,IH),YDGP5%UF(:,:,IH),YDGP5%VF(:,:,IH),YDGP5%TF(:,:,IH),YDGP5%QF(:,:,IH),&
          & YDGP5%TS(:,IH),YDGP5%WS(:,IH),YDGP5%VEG(:,IH),YDGP5%SN(:,IH),YDGP5%LS(:,IH),YDGP5%Z0(:,IH), &
          & ZXPP5,YDGP5%HV(:,IH),YDGP5%Z0H(:,IH),YDGP5%ARG(:,IH),YDGP5%WSI(:,IH))

      ENDIF

    ENDIF

  ELSEIF(JVNM==VARNO%SFALL ) THEN

    ! Surface operators CANARI
    IF (LLDIRECT) CALL PPOBSN(YDGP5,YDGP5%NDLEN,IMXCOUNT,CLV,ICOUNT,IDF,ZXPP)

  ELSEIF(JVNM==VARNO%PS) THEN

    ! Surface pressure, with height as vertical coordinate ZVPOBS is height
    CALL PPNEW(YDGP5,ZVPOBS,ICOUNT,ZXPP,CDPAR=CLV,LDHEIGHT=.TRUE.,KSLCT=1,YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)

  ELSEIF(JVNM==VARNO%U .AND. LL_MEAN_UV) THEN

    ! Mean layer wind (for SATOB/AMVs)
    SELECT CASE (TRIM(SATOBGRP_TABLE(YDSET%GROUP)%OBS_OPER))
      CASE ('Gauss average','Boxcar average')
        ! Function averaging
        ALLOCATE(ZUV(YDGP5%NDLEN,YDGP5%NFLEVG,2))
        ALLOCATE(ZW(YDGP5%NDLEN,YDGP5%NFLEVG))
        ALLOCATE(ZTAU(YDGP5%NDLEN,IMXCOUNT,YDGP5%NFLEVG))

        IF (LLDIRECT) THEN

          CALL MEANUV_WEIGHTS(YDGP5%NDLEN,IMXCOUNT,YDGP5%NFLEVG,&
            & SATOBGRP_TABLE(YDSET%GROUP)%OBS_OPER,ZTAU,ZVPOBS,&
            & YDGP5%PRESF(:,:,IH),SATOBGRP_TABLE(YDSET%GROUP)%SIGMA,ZW)

          ZUV(:,1:YDGP5%NFLEVG,1) = YDGP5%UF(:,1:YDGP5%NFLEVG,IH)
          ZUV(:,1:YDGP5%NFLEVG,2) = YDGP5%VF(:,1:YDGP5%NFLEVG,IH)

          CALL MEANUV_AVERAGE(YDGP5%NDLEN,IMXCOUNT,YDGP5%NFLEVG,ZUV,ZW,ZXPP)

        ELSE
          ALLOCATE(ZUV5(YDGP5%NDLEN,YDGP5%NFLEVG,2))
          ALLOCATE(ZW5(YDGP5%NDLEN,YDGP5%NFLEVG))

          IF (LLTL) THEN
            CALL MEANUV_WEIGHTSTL(YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,YDGP5%NFLEVG,&
              & SATOBGRP_TABLE(YDSET%GROUP)%OBS_OPER,ZTAU,ZVPOBS,&
              & YDGP5%PRESF(:,:,IH),YDGP_TL%PRESF(:,:,IH),&
              & SATOBGRP_TABLE(YDSET%GROUP)%SIGMA,ZW5,ZW)

            ZUV5(:,1:YDGP5%NFLEVG,1) = YDGP5%UF(:,1:YDGP5%NFLEVG,IH)
            ZUV5(:,1:YDGP5%NFLEVG,2) = YDGP5%VF(:,1:YDGP5%NFLEVG,IH)
            ZUV(:,1:YDGP5%NFLEVG,1) = YDGP_TL%UF(:,1:YDGP5%NFLEVG,IH)
            ZUV(:,1:YDGP5%NFLEVG,2) = YDGP_TL%VF(:,1:YDGP5%NFLEVG,IH)

            CALL MEANUV_AVERAGETL(YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,YDGP5%NFLEVG,&
              & ZUV5,ZUV,ZW5,ZW,ZXPP)

          ELSEIF (LLAD) THEN
            ZUV = 0.0_JPRB
            ZW = 0.0_JPRB

            CALL MEANUV_WEIGHTS(YDGP5%NDLEN,IMXCOUNT,YDGP5%NFLEVG,&
              & SATOBGRP_TABLE(YDSET%GROUP)%OBS_OPER,ZTAU,ZVPOBS,&
              & YDGP5%PRESF(:,:,IH),SATOBGRP_TABLE(YDSET%GROUP)%SIGMA,ZW5)

            ZUV5(:,1:YDGP5%NFLEVG,1) = YDGP5%UF(:,1:YDGP5%NFLEVG,IH)
            ZUV5(:,1:YDGP5%NFLEVG,2) = YDGP5%VF(:,1:YDGP5%NFLEVG,IH)

            CALL MEANUV_AVERAGEAD(YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,YDGP5%NFLEVG,&
              & ZUV5,ZUV,ZW5,ZW,ZXPP)

            YDGP_AD%UF(:,1:YDGP5%NFLEVG,IH) = ZUV(:,1:YDGP5%NFLEVG,1)
            YDGP_AD%VF(:,1:YDGP5%NFLEVG,IH) = ZUV(:,1:YDGP5%NFLEVG,2)

            CALL MEANUV_WEIGHTSAD(YDGP5%NDLEN,YDGP5%NDLEN,IMXCOUNT,YDGP5%NFLEVG,&
              & SATOBGRP_TABLE(YDSET%GROUP)%OBS_OPER,ZTAU,ZVPOBS,&
              & YDGP5%PRESF(:,:,IH),YDGP_AD%PRESF(:,:,IH),&
              & SATOBGRP_TABLE(YDSET%GROUP)%SIGMA,ZW5,ZW)
          ENDIF
          DEALLOCATE(ZUV5,ZW5)
        ENDIF
        DEALLOCATE(ZUV,ZW,ZTAU)

      CASE DEFAULT
        CALL ABOR1("Unimplemented observation operator choice for AMVs")
    END SELECT

  ELSEIF(JVNM==VARNO%SOILM) THEN

    IF (LLDIRECT) THEN
      ! ASCAT Soil Moisture
      DO JNLV=1,IMXCOUNT
        DO JOBS=1,YDGP5%NDLEN
          IF(JNLV > ICOUNT(JOBS)) CYCLE
          ! nullify soil moisture if Temperature is below 0 or snow is present
          ! under these conditions soil moisture is not correct
          ! AJGDB this looks like a bug as the near-surface level is at YDGP5%NFLEVG.
          ! This code is checking TOA temperature...
          IF ((YDGP5%TF(JOBS,1,IH) > 273.15).AND.(YDGP5%SN(JOBS,IH) < 0.1)) THEN
            ZXPP(JOBS,JNLV,1)=MAX(1.E-10_JPRB,YDGP5%WS(JOBS,IH))
          ENDIF
        ENDDO
      ENDDO
    ENDIF

  ENDIF

  !*           CANARI CALLS CALVER

  IF(LCANARI) THEN
    IF(JVNM==VARNO%U  .OR. JVNM==VARNO%T  .OR. JVNM==VARNO%RH  .OR.(&
      & JVNM==VARNO%U10M .OR. JVNM==VARNO%SCATU).OR. JVNM==VARNO%T2M .OR. JVNM==VARNO%RH2M .OR.&
      & JVNM==VARNO%Z  .OR. JVNM==VARNO%TS .OR. JVNM==VARNO%SFALL .OR.&
      & JVNM==VARNO%RR .OR. JVNM==VARNO%Q  .OR. JVNM==VARNO%PWC ) THEN

      !* Thib : to be removed asap
!      CALL ABOR1('OBSOP_CONV/CANARI: YDGOM and MDBFGE must be avoided in CALVER')

!AJGDB Need to remove direct GOM access from CALVER (instead add the required fields to GOM_PLUS and get them there)
!Thib : use ROBODY as argument instead of MDBFGE
!       CALL CALVER(YDGP5%NDLEN,YDSET%MXBDY,YDSET%ID,IMXCOUNT,IPNLV,ZVPOBS,&
!             & ICOUNT,YDGP5%PRESF(:,:,IH),MDBFGE,YDGOM)

    ENDIF
  ENDIF

  IF ( LCANARI .OR. LMFSCREEN ) THEN
    IF(JVNM==VARNO%DZ ) THEN

       !* Thib : to be removed asap
!       CALL ABOR1('OBSOP_CONV/CANARI: YDGOM, MDBFGE and MDBRBOE must be avoided in CALVER')

!       CALL CALVER(YDGP5%NDLEN,YDSET%MXBDY,YDSET%ID,IMXCOUNT,IPNLV,ZVPOBS,&
!          & ICOUNT,YDGP5%PRESF(:,:,IH),MDBFGE,YDGOM)
!       CALL CALVER(YDGP5%NDLEN,YDSET%MXBDY,YDSET%ID,IMXCOUNT,IPNLV,ZVPOBS_L,&
!          & ICOUNT,YDGP5%PRESF(:,:,IH),MDBRBOE,YDGOM)
    ENDIF
  ENDIF


  ! Transfer PP-values (i.e. the model equivalents of the observations)
  ! to their location in PHOFX
  ! Design note: "if" tests are knowingly kept inside this loop to preserve readability/maintainability
  IF (.NOT.LLAD) THEN

    DO JNLV=1,IMXCOUNT
      DO JOBS=1,YDGP5%NDLEN
        IF (JNLV > ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)

        IF(LL_WIND) THEN
          PHOFX(JOBS,IBDY  )=ZXPP(JOBS,JNLV,1)
          PHOFX(JOBS,IBDY+1)=ZXPP(JOBS,JNLV,2)
        ELSEIF(JVNM==VARNO%LOS) THEN
          ! Horizontal line-of-sight wind operator
          ! Used for Aeolus Doppler Wind Lidar
          ZAZIM=SATHDR%DATA(JOBS,SATHDR%AZIMUTH_AT_SAT)
          ZSIN_AZIM=SIN(ZAZIM)
          ZCOS_AZIM=COS(ZAZIM)
          ZHLS=-ZXPP(JOBS,JNLV,1)*ZSIN_AZIM-ZXPP(JOBS,JNLV,2)*ZCOS_AZIM
          PHOFX(JOBS,IBDY)=ZHLS

          ! Fill in the Aeolus L2C product information
          IF (LDSCREEN.AND..NOT.LLTL) THEN  !first trajectory
            SATHDR%DATA(JOBS,SATHDR%U_FG_AT_AEOLUS_L2C)=ZXPP(JOBS,JNLV,1) !u component
            SATHDR%DATA(JOBS,SATHDR%V_FG_AT_AEOLUS_L2C)=ZXPP(JOBS,JNLV,2) !v component
            SATHDR%DATA(JOBS,SATHDR%HLOS_FG_AT_AEOLUS_L2C)=ZHLS !HLOS
          ENDIF

          IF (LDFINAL.AND..NOT.LLTL) THEN  !final trajectory
            SATHDR%DATA(JOBS,SATHDR%U_AN_AT_AEOLUS_L2C)=ZXPP(JOBS,JNLV,1) !u component
            SATHDR%DATA(JOBS,SATHDR%V_AN_AT_AEOLUS_L2C)=ZXPP(JOBS,JNLV,2) !v component
            SATHDR%DATA(JOBS,SATHDR%HLOS_AN_AT_AEOLUS_L2C)=ZHLS !HLOS
          ENDIF

        ELSEIF(LL_LAYER) THEN
          PHOFX(JOBS,IBDY) = ZLAYL(1)*ZXPP(JOBS,JNLV,1) &
                          & +ZLAYL(2)*ZXPP(JOBS,JNLV,2)
        ELSE
          PHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)
        ENDIF

      ENDDO
    ENDDO
  ENDIF

  ! Deallocate
  DEALLOCATE(ZXPP,ZINTH,ZVPOBS,ZVPOBS_L)
  IF (.NOT.LLDIRECT) DEALLOCATE(ZXPP5)

ENDDO 

IF (LHOOK) CALL DR_HOOK('OBSOP_CONV',1,ZHOOK_HANDLE)

END SUBROUTINE OBSOP_CONV
