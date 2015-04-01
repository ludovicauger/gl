SUBROUTINE GHG_AK_AD(KDLEN,KLEN,KDCOUNT,CDPAR,KCOUNT,&
 & KAK,PWAK,PAPAK,PRESO,PXP,PXPD,YDGEMSPROF,&
 & KDPP,PXGHG,&
 & PRESH5,PRESF5,PXP5,PXPD5,YDGEMSPROF5)  

!**** GHG_AK_AD - Adjoint of Observation operator for GHG

!     A. Dethof              ECMWF           22-Feb-06

!     PURPOSE
!     -------

!        FIND OUT A GRADIENT WITH RESPECT TO POST-PROCESSED VALUES.

!**   INTERFACE
!     ---------

!        CALL GHG_AK_AD(KDLEN,KLEN,KDCOUNT,CDPAR,KCOUNT,
!    I                  KAK,PWAK,PAPAK,PRESO,PXP,PXPD,YDGEMSPROF,
!    O                  KDPP,PXGHG,
!    R                  PRESH5,PRESF5,PXP5,PXPD5,YDGEMSPROF5)
!     WHERE KDLEN   : FIRST DIMENSION (Observations)            (INPUT)
!           KLEN    : ACTUAL NUMBER OF OBSERVATIONS             (INPUT)
!           KDCOUNT : SECOND DIMENSION (Data)                   (INPUT)
!           CDPAR   : PARAMETER FOR POST-PROCESSING             (INPUT)
!           KCOUNT  : COUNTER FOR THE PARTICULAR OBS. PARAMETER (INPUT)
!           KAK     : Number of averaging kernel elements       (INPUT)
!           PWAK    : Weights for averaging kernels             (INPUT)
!           PAPAK   : Apriori values for averaging kernels      (INPUT)
!           PRESO   : Output PRESSURES (ak pressures)           (INPUT)
!           PXP     : GRADIENT WITH RESPECT TO PXP5             (INOUT)
!           PXPD    : ..................                        (INOUT)
!           YDGEMSPROF: GRADIENT WITH RESPECT TO YDGEMSPROF5      (INOUT)
!           KDPP    : Number of fields, dimension of PXPP
!           PXGHG   : GHG layer value                           (INPUT)
!           PRESH5  : HALF LEVEL PRESSURES                      (INPUT)
!           PRESF5  : FULL LEVEL PRESSURES                      (INPUT)
!           PXP5    : INTERMEDIATE ARRAY                        (INPUT)
!           PXPD5   : ..................                        (INPUT)
!           YDGEMSPROF5: GEMS array containing GHG mixing ratios (INPUT)


!        GHG_AK_AD IS CALLED FROM HOPAD

!**   METHOD
!     ------

!        CALL TO PPPWCAD POST-PROCESSING ROUTINE

!**   EXTERNALS
!     ---------

!        PPFLEV  - FIND PRESSURE LEVEL UNDER SPECIFIED PRESSURES
!        PPPWCAD - Calculate columns above model levels

!**   AUTHOR  
!     ------
!     A.Dethof    22-Feb-2006: Adjoint of obs operator for GHG variables 
!                              using averaging kernels

!**   MODIFICATIONS
!     -------------
!     S.Massart    12-Nov-2012: Adapt from GRG_AK_AD
!     S.Massart    09-Jan-2014: Add CO2 
!                               and correction of surface pressure with Q
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE PARCMA   , ONLY : JPMX_AK
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMLUN   , ONLY : NULERR
USE YOMCST   , ONLY : RG, RMD, RMV, RMCH4, RMCO2
USE YOMOBS   , ONLY : LGHGDRYPSH
USE YOM_YGFL , ONLY : YGFL
USE TYPE_GEMS_PROFILES, ONLY : TYPE_GEMSPROF

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDCOUNT
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDPAR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOUNT(KDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KAK(KDLEN,KDCOUNT)  
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWAK(KDLEN,KDCOUNT,JPMX_AK) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPAK(KDLEN,KDCOUNT,JPMX_AK)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESO(KDLEN,KDCOUNT,JPMX_AK) 
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PXP(KDLEN,0:YRDIMV%NFLEVG,YRDIMF%NPPM) 
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PXPD(KDLEN,0:YRDIMV%NFLEVG,YRDIMF%NPPM) 
TYPE (TYPE_GEMSPROF),INTENT(INOUT) :: YDGEMSPROF(KDLEN,YGFL%NGEMS)
INTEGER(KIND=JPIM),INTENT(IN)    :: KDPP
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXGHG(KDLEN,KDCOUNT,KDPP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESH5(KDLEN,0:YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5(KDLEN,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXP5(KDLEN,0:YRDIMV%NFLEVG,YRDIMF%NPPM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXPD5(KDLEN,0:YRDIMV%NFLEVG,YRDIMF%NPPM) 
TYPE (TYPE_GEMSPROF),INTENT(IN) :: YDGEMSPROF5(KDLEN,YGFL%NGEMS)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM), ALLOCATABLE :: ILEVB(:,:,:)
LOGICAL, ALLOCATABLE :: LLBELO(:,:),LLBLOW(:),LLBELS(:,:),LLBLES(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPRESO(:,:), ZLNPRESO(:,:)

REAL(KIND=JPRB), ALLOCATABLE :: ZXGHG(:) 
REAL(KIND=JPRB), ALLOCATABLE :: ZGEMSMODEL(:,:),ZGEMSMODEL5(:,:),ZGEMS_AK(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGEMS_Q5(:,:), ZGEMS_QAK5(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGEMS_FDRY(:,:)

INTEGER(KIND=JPIM)            :: ISLCT
INTEGER(KIND=JPIM)            :: JGEMS,JGHG,JLEN, JAK
INTEGER(KIND=JPIM)            :: ILEN,IMXCNT,IMXKAK,INPP,IAK
INTEGER(KIND=JPIM)            :: JLEVP
LOGICAL                       :: LLWET_MODEL
LOGICAL, DIMENSION(YGFL%NGHG) :: LLGHG
REAL(KIND=JPRB)               :: ZRGI, ZMMR2VMR
REAL(KIND=JPRB)               :: ZDP, ZDPSUM, ZDPSUM_NOAP, ZDPSUM_AP, ZCOL
REAL(KIND=JPRB)               :: ZHOOK_HANDLE


!     ------------------------------------------------------------------

#include "pppwcad.intfb.h"
#include "ppintp.intfb.h"
#include "ppflev.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GHG_AK_AD',0,ZHOOK_HANDLE)
ASSOCIATE(NGEMS=>YGFL%NGEMS, NGHG=>YGFL%NGHG, YGHG=>YGFL%YGHG, &
 & NPPM=>YRDIMF%NPPM, &
 & NFLEVG=>YRDIMV%NFLEVG)
!     ------------------------------------------------------------------

!*    1.  PREPARATION

IF (CDPAR == 'CO2') THEN 
  ZMMR2VMR=RMD/RMCO2
ELSEIF (CDPAR == 'CH4') THEN 
  ZMMR2VMR=RMD/RMCH4
ELSE   
  WRITE(NULERR,*) 'GHG_AK_AD: ROUTINE DOES NOT RECONIZE PARAMETER =',CDPAR
  CALL ABOR1('GHG_AK_AD: ROUTINE DOES NOT RECONIZE THE INPUT PARAMETER')
ENDIF 
ZRGI=1.0_JPRB/RG
INPP=0
LLWET_MODEL=.FALSE.


!*    1.1 MAX. NO. OF LEVELS/obs

ILEN   = KLEN
IMXCNT = MAXVAL(KCOUNT(1:ILEN))
IF(IMXCNT > 1) THEN
  WRITE(NULERR,*) 'GHG_AK_AD: ROUTINE DOES NOT WORK FOR IMXCNT>1. IMXCNT=',IMXCNT
  CALL ABOR1('GHG_AK_AD: ROUTINE DOES NOT WORK FOR IMXCNT>1.')
ENDIF
IMXKAK=MAXVAL(KAK(1:ILEN,1:IMXCNT))

!*    1.2 GHG VARIABLE ? 

DO JGHG=1,NGHG
  LLGHG(JGHG)=CDPAR == TRIM(YGHG(JGHG)%CNAME)
ENDDO

!*    1.3 Pressure initialisarion

!** Initialisation 

ALLOCATE(ZPRESO(KDLEN,IMXKAK+1))
ALLOCATE(ZLNPRESO(KDLEN,IMXKAK+1))
ZPRESO(:,:)=0.0_JPRB
ZLNPRESO(:,:)=0.0_JPRB

!** Fill with the observation AK pressure levels 
!   and LN(P) WITH A SPECIAL TRAITMENT WHEN PRESSURE EQUAL 0 

DO JLEN=1,ILEN     ! loop over observations  (header entries)
  JAK = KAK(JLEN,1)
  ZPRESO(JLEN,1:JAK)=PRESO(JLEN,1,1:JAK)  
  ZPRESO(JLEN,JAK+1:IMXKAK+1)=PRESH5(JLEN,NFLEVG)
  DO JLEVP=1,JAK
    IF (ZPRESO(JLEN,JLEVP) == 0.0_JPRB) THEN 
      ZLNPRESO(JLEN,JLEVP) = LOG(PRESF5(JLEN,1))
    ELSE
      ZLNPRESO(JLEN,JLEVP) = LOG(ZPRESO(JLEN,JLEVP))
    ENDIF 
ENDDO
ENDDO 
  
!*    2. GHG variables:
!        Interpolate model values to averaging kernel  pressures 
!        and calculate model equivalent of obs as SUM(pgrg*wak)

JGHG=0
DO JGEMS=1,NGEMS
  IF(YDGEMSPROF5(1,JGEMS)%CSPECIES=='GHG') THEN
    JGHG=JGHG+1
    IF(LLGHG(JGHG)) THEN
      IF(INPP+1 > KDPP) CALL ABOR1('GHG_AK_AD: KDPP EXCEEDED, GHG')
      INPP=INPP+1

      ALLOCATE(ZXGHG(KDLEN) )
      ALLOCATE(ZGEMSMODEL(KDLEN,0:NFLEVG))
      ALLOCATE(ZGEMSMODEL5(KDLEN,0:NFLEVG))
      ALLOCATE(ZGEMS_AK(KDLEN,IMXKAK+1))
      ALLOCATE(ZGEMS_Q5(KDLEN,0:NFLEVG))
      ALLOCATE(ZGEMS_QAK5(KDLEN,IMXKAK+1))
      ALLOCATE(ZGEMS_FDRY(KDLEN,IMXKAK+1))
      ZXGHG      = 0.0_JPRB
      ZGEMS_QAK5 = 0.0_JPRB
      ZGEMS_FDRY = 0.0_JPRB
      DO JLEN=1,ILEN
        ZGEMSMODEL5(JLEN,0)= YDGEMSPROF5(JLEN,JGEMS)%MODELPROF(1)*ZMMR2VMR
        ZGEMSMODEL5(JLEN,1:NFLEVG)= YDGEMSPROF5(JLEN,JGEMS)%MODELPROF(:)*ZMMR2VMR
        ZGEMS_Q5(JLEN,0)= YDGEMSPROF5(JLEN,JGEMS)%QPROF(1) 
        ZGEMS_Q5(JLEN,1:NFLEVG)= YDGEMSPROF5(JLEN,JGEMS)%QPROF(1:NFLEVG) 
      ENDDO

!*    2.3 FIND OUT PRESSURE LEVEL BELOW SPECIFIED (OBSERVED) PRESSURES

      ALLOCATE(ILEVB(KDLEN,IMXKAK+1,NPPM))
      ALLOCATE(LLBELO(KDLEN,IMXKAK+1))
      ALLOCATE(LLBELS(KDLEN,IMXKAK+1))
      ALLOCATE(LLBLOW(IMXKAK+1))
      ALLOCATE(LLBLES(IMXKAK+1))
      !
      CALL PPFLEV(KDLEN,1,ILEN,NFLEVG,IMXKAK+1,NPPM,ZPRESO,PRESH5,PRESF5,ILEVB,&
        & LLBELO,LLBELS,LLBLOW,LLBLES) 
      !  
      DO JLEN=1,ILEN
        JAK = KAK(JLEN,1)
        LLBELS(JLEN,JAK+1:IMXKAK+1) = .TRUE.        
        LLBLES(JAK+1:IMXKAK+1) = .TRUE.
      ENDDO  

!*    2.2. Apply dry correction to pressure and concentrations

      IF (LGHGDRYPSH) THEN 
        !  
        !  Interpolation of the Q profile to the AK pressure levels (Full level)
        !  
        ISLCT=3
        CALL PPINTP(KDLEN,1,ILEN,NFLEVG,IMXKAK+1,1,NPPM,ILEVB,ISLCT,&
          & LLBELS,LLBLES,ZLNPRESO,PXP5,PXPD5,&
          & ZGEMS_Q5,ZGEMS_QAK5)  
        !
        ! Compute the dry coefficient 
        ! 
        IF (LLWET_MODEL) THEN 
          ZGEMS_FDRY(:,:)= RMD /RMV * ZGEMS_QAK5(:,:) / &
            &  (1.0_JPRB - ZGEMS_QAK5(:,:))
        ENDIF 
      ENDIF 

!*    2.4. Calculate columns above AK pressure levels for GHG profile


      ZGEMS_AK(:,:)   =0.0_JPRB
      ZGEMSMODEL(:,:) = 0.0_JPRB
      DO JLEN=1,ILEN     ! loop over observations  (header entries)
        ZDPSUM_AP   = 0.0_JPRB
        ZDPSUM_NOAP = 0.0_JPRB
        JAK = KAK(JLEN,1)
        DO IAK=1,JAK
          ! If the first AK pressure level is the top of the model
          IF (( IAK == 1) .AND. (ZPRESO(JLEN,IAK) == 0.0_JPRB)) THEN
            ZDP=ZPRESO(JLEN,IAK+1)
          ! If the first AK pressure level is not the top of the model
          ELSE 
            ZDP=ZPRESO(JLEN,IAK+1)-ZPRESO(JLEN,IAK)
          ENDIF
          ! Add the partial pressure
          ZDPSUM_AP = ZDPSUM_AP + ZDP * (1.0_JPRB-ZGEMS_QAK5(JLEN,IAK)) * ZRGI
          ZDPSUM_NOAP = ZDPSUM_NOAP + PWAK(JLEN,1,IAK) * ZDP * ZRGI
        ENDDO
        ! A priori profile avalailable
        IF ( MAXVAL(PAPAK(JLEN,1,1:JAK)) > 0.0_JPRB ) THEN 
          ZDPSUM =ZDPSUM_AP
        ELSE   
          ZDPSUM =ZDPSUM_NOAP
        ENDIF

        ! A priori profile avalailable
        IF ( JAK > 1_JPIM) &
          & ZXGHG(JLEN)=PXGHG(JLEN,1,INPP) / ZDPSUM
        DO IAK=JAK,1,-1
           ! Add the partial colunm
           ZCOL = PWAK(JLEN,1,IAK)*ZXGHG(JLEN) * &
           &    (1.0_JPRB-ZGEMS_QAK5(JLEN,IAK))* &
           &    (1.0_JPRB+ZGEMS_FDRY(JLEN,IAK))
         ! If the first AK pressure level is the top of the model
          IF (( IAK == 1) .AND. (ZPRESO(JLEN,IAK) == 0.0_JPRB)) THEN
            ZGEMS_AK(jlen,IAK+1)=ZGEMS_AK(jlen,IAK+1)+ZCOL
          ! If the first AK pressure level is not the top of the model
          ELSE 
            ZGEMS_AK(jlen,IAK+1)=ZGEMS_AK(jlen,IAK+1)+ZCOL
            ZGEMS_AK(jlen,IAK)=ZGEMS_AK(jlen,IAK)-ZCOL
          ENDIF
        ENDDO
      ENDDO


      CALL PPPWCAD(KDLEN,1,ILEN,NFLEVG,IMXKAK+1,1,NPPM,ILEVB,&
       & ZPRESO,ZLNPRESO,LLBELS,LLBLES,&
       & PXP,PXPD,ZGEMSMODEL,&
       & ZGEMS_AK,&
       & PXP5,PXPD5,ZGEMSMODEL5)  

      DO JLEN=1,ILEN
        YDGEMSPROF(JLEN,JGEMS)%MODELPROF(1:NFLEVG)=&
        & YDGEMSPROF(JLEN,JGEMS)%MODELPROF(1:NFLEVG)+&
        & ZGEMSMODEL(JLEN,1:NFLEVG)*ZMMR2VMR
        YDGEMSPROF(JLEN,JGEMS)%MODELPROF(1)=&
        & YDGEMSPROF(JLEN,JGEMS)%MODELPROF(1) + &
        & ZGEMSMODEL(JLEN,0)*ZMMR2VMR
      ENDDO


      DEALLOCATE(ZXGHG,ZGEMSMODEL,ZGEMSMODEL5,ZGEMS_AK,ZGEMS_Q5,ZGEMS_QAK5,ZGEMS_FDRY)
      DEALLOCATE(ILEVB,LLBELO,LLBELS,LLBLOW,LLBLES)

    ENDIF
  ENDIF
ENDDO

DEALLOCATE(ZPRESO,ZLNPRESO)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GHG_AK_AD',1,ZHOOK_HANDLE)
END SUBROUTINE GHG_AK_AD
