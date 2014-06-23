SUBROUTINE GHG_AK_TL(KDLEN,KLEN,KDCOUNT,CDPAR,KCOUNT,&
 & KAK,PWAK,PAPAK,PRESO,PXP,PXPD,YDGEMSPROF,&
 & KDPP,PXGEMS, &
 & PRESH5,PRESF5,PXP5,PXPD5,YDGEMSPROF5)  

!**** GHG_AK_TL - Observation operator for GHG based on ppobsatl.F90
!                 Tangent linear version.

!     A. Dethof              ECMWF           22-Feb-2006

!     PURPOSE
!     -------

!        FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBSERVED.

!**   INTERFACE
!     ---------

!        CALL GHG_AK_TL(KDLEN,KLEN,KDCOUNT,CDPAR,KCOUNT,
!    I                  KAK,PWAK,PAPAK,PRESO,PXP,PXPD,YDGEMSPROF,
!    O                  KDPP,PXGEMS, &
!    R                  PRESH5,PRESF5,PXP5,PXPD5,YDGEMSPROF5)
! WHERE KDLEN   : FIRST DIMENSION (Observations)                      (INPUT)
!       KLEN    : ACTUAL NUMBER OF OBSERVATIONS                       (INPUT)
!       KDCOUNT : SECOND DIMENSION (Data)                             (INPUT)
!       CDPAR   : PARAMETER FOR POST-PROCESSING                       (INPUT)
!       KCOUNT  : COUNTER FOR THE PARTICULAR OBS. PARAMETER           (INPUT)
!       KAK     : Number of averaging kernel elements                 (INPUT)
!       PWAK    : Weights for averaging kernels                       (INPUT)
!       PAPAK   : Apriori values for averaging kernels                (INPUT)
!       PRESO   : Output PRESSURES (ak pressures)                     (INPUT)
!       PXP     : Perturb in INTERMEDIATE ARRAY                       (INPUT)
!       PXPD    : Perturb in ..................                       (INPUT)
!       YDGEMSPROF: Perturb in GEMS species (GHG) AT MODEL FULL LEVELS (INPUT)
!       KDPP    : Number of fields, dimension of PXPP.
!       PXGEMS   : GHG layer value                                     (OUTPUT)
!       PRESH5  : HALF LEVEL PRESSURES                                (INPUT)
!       PRESF5  : FULL LEVEL PRESSURES                                (INPUT)
!       PXP5    : INTERMEDIATE ARRAY                                  (INPUT)
!       PXPD5   : ..................                                  (INPUT)
!       YDGEMSPROF5: GEMS species (GHG) AT MODEL FULL LEVELS           (INPUT)

!        GHG_AK_TL IS CALLED FROM HOPTL

!**   METHOD
!     ------

!        CALL TO PPPWCTL POST-PROCESSING ROUTINE

!**   EXTERNALS
!     ---------

!        PPFLEV  - FIND PRESSURE LEVEL UNDER SPECIFIED PRESSURES
!        PPPWCTL - CALCULATE Columns above model levels

!**   AUTHOR  
!     ------
!     A.Dethof    22-Feb-2006: Obs operator for GHG variables 
!                              using averaging kernels

!**   MODIFICATIONS
!     -------------
!     S.Massart    12-Nov-2012: Adapt from GRG_AK_TL
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE PARCMA   , ONLY : JPMX_AK
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOM_YGFL , ONLY : YGFL
USE YOMLUN   , ONLY : NULERR
USE YOMCST   , ONLY : RG, RMD, RMCH4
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXP(KDLEN,0:YRDIMV%NFLEVG,YRDIMF%NPPM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXPD(KDLEN,0:YRDIMV%NFLEVG,YRDIMF%NPPM) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDPP
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXGEMS(KDLEN,KDCOUNT,KDPP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESH5(KDLEN,0:YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5(KDLEN,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXP5(KDLEN,0:YRDIMV%NFLEVG,YRDIMF%NPPM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXPD5(KDLEN,0:YRDIMV%NFLEVG,YRDIMF%NPPM)
TYPE (TYPE_GEMSPROF),INTENT(IN)  :: YDGEMSPROF(KDLEN,YGFL%NGEMS)
TYPE (TYPE_GEMSPROF),INTENT(IN)  :: YDGEMSPROF5(KDLEN,YGFL%NGEMS)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM), ALLOCATABLE :: ILEVB(:,:,:)
LOGICAL, ALLOCATABLE :: LLBELO(:,:),LLBLOW(:),LLBELS(:,:),LLBLES(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZLNPRESO(:,:)

REAL(KIND=JPRB), ALLOCATABLE :: ZGEMSMODEL(:,:),ZGEMSMODEL5(:,:),ZGEMS_AK(:,:)

REAL(KIND=JPRB) :: ZPRESO(KDLEN,JPMX_AK),ZDP, ZDPSUM, ZCOL

INTEGER(KIND=JPIM) :: JGEMS,JGHG,JLEN
INTEGER(KIND=JPIM) :: ILEN,IMXCNT,IMXKAK,INPP,IAK
INTEGER(KIND=JPIM) :: JLEVP
LOGICAL, DIMENSION(YGFL%NGHG) :: LLGHG
REAL(KIND=JPRB) :: ZRGI, ZMMR2VMRCH4
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "pppwctl.intfb.h"
#include "ppflev.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE(NPPM=>YRDIMF%NPPM, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NGHG=>YGFL%NGHG, YGHG=>YGFL%YGHG, NGEMS=>YGFL%NGEMS)
IF (LHOOK) CALL DR_HOOK('GHG_AK_TL',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*    1.  PREPARATION

ZMMR2VMRCH4=RMD/RMCH4
ZRGI=1.0_JPRB/RG


!*    1.1 MAX. NO. OF LEVELS/obs

ILEN   = KLEN
IMXCNT = MAXVAL(KCOUNT(1:ILEN))
IF(IMXCNT > 1) THEN
  WRITE(NULERR,*) 'GHG_AK_TL: ROUTINE DOES NOT WORK FOR IMXCNT>1. IMXCNT=',IMXCNT
  CALL ABOR1('GHG_AK_TL: ROUTINE DOES NOT WORK FOR IMXCNT>1.')
ENDIF
IMXKAK=MAXVAL(KAK(1:ILEN,1:IMXCNT))

DO JGHG=1,NGHG
  LLGHG(JGHG)=CDPAR == TRIM(YGHG(JGHG)%cname)
ENDDO

INPP=0

ALLOCATE(ILEVB(KDLEN,IMXKAK+1,NPPM))
ALLOCATE(LLBELO(KDLEN,IMXKAK+1))
ALLOCATE(LLBELS(KDLEN,IMXKAK+1))
ALLOCATE(LLBLOW(IMXKAK+1))
ALLOCATE(LLBLES(IMXKAK+1))
ALLOCATE(ZLNPRESO(KDLEN,IMXKAK+1))

!*    1.2 FIND OUT PRESSURE LEVEL BELOW SPECIFIED (OBSERVED) PRESSURES

ZPRESO(:,:)=0.0_JPRB
ZLNPRESO(:,:)=0.0_JPRB

ZPRESO(1:ILEN,1:IMXKAK)=PRESO(1:ILEN,1,1:IMXKAK)
ZPRESO(1:ILEN,IMXKAK+1)=PRESH5(1:ILEN,NFLEVG)

CALL PPFLEV(KDLEN,1,ILEN,NFLEVG,IMXKAK+1,NPPM,&
 & ZPRESO,PRESH5,PRESF5,&
 & ILEVB,&
 & LLBELO,LLBELS,LLBLOW,LLBLES)  

!*    1.3 LN(P)

DO JLEVP=1,IMXKAK+1
  ZLNPRESO(1:ILEN,JLEVP) = LOG(ZPRESO(1:ILEN,JLEVP))
ENDDO

!*    2. GHG variables:
!        Interpolate model values to averaging kernel  pressures 
!        and calculate model equivalent of obs as SUM(pgrg*wak)

JGHG=0
DO JGEMS=1,NGEMS
  IF(YDGEMSPROF5(1,JGEMS)%CSPECIES=='GHG') THEN
    JGHG=JGHG+1
    IF(LLGHG(JGHG)) THEN
      IF(INPP+1 > KDPP) CALL ABOR1('GHG_AK_TL: KDPP EXCEEDED, GHG')
      INPP=INPP+1
      ALLOCATE(ZGEMSMODEL(KDLEN,0:NFLEVG))
      ALLOCATE(ZGEMSMODEL5(KDLEN,0:NFLEVG))
      ALLOCATE(ZGEMS_AK(KDLEN,IMXKAK+1))
      DO JLEN=1,ILEN
        ZGEMSMODEL(JLEN,0)=YDGEMSPROF(JLEN,JGEMS)%MODELPROF(1)*ZMMR2VMRCH4
        ZGEMSMODEL(JLEN,1:NFLEVG)=YDGEMSPROF(JLEN,JGEMS)%MODELPROF(1:NFLEVG)*ZMMR2VMRCH4
        ZGEMSMODEL5(JLEN,0)=YDGEMSPROF5(JLEN,JGEMS)%MODELPROF(1)*ZMMR2VMRCH4
        ZGEMSMODEL5(JLEN,1:NFLEVG)=YDGEMSPROF5(JLEN,JGEMS)%MODELPROF(1:NFLEVG)*ZMMR2VMRCH4
      ENDDO

      CALL PPPWCTL(KDLEN,1,ILEN,NFLEVG,IMXKAK+1,1,NPPM,ILEVB,&
       & PRESO,ZLNPRESO,LLBELS,LLBLES,&
       & PXP,PXPD,ZGEMSMODEL,&
       & ZGEMS_AK,&
       & PXP5,PXPD5,ZGEMSMODEL5)  

      PXGEMS(:,:,:)=0.0_JPRB
      DO JLEN=1,ILEN     ! loop over observations  (header entries)
        ZDPSUM = 0.0_JPRB
        DO IAK=1,IMXKAK
          ! If the first AK pressure level is the top of the model
          IF (( IAK == 1) .AND. (ZPRESO(JLEN,IAK) == 0.0_JPRB)) THEN
            ZDP=ZPRESO(JLEN,IAK+1)
            ZCOL=ZGEMS_AK(jlen,IAK+1)
          ! If the first AK pressure level is not the top of the model
          ELSE 
            ZDP=ZPRESO(JLEN,IAK+1)-ZPRESO(JLEN,IAK)
            ZCOL=ZGEMS_AK(jlen,IAK+1)-ZGEMS_AK(jlen,IAK)
          ENDIF
          ! Add the partial colunm
          ZDPSUM = ZDPSUM + PWAK(JLEN,1,IAK) * ZDP * ZRGI
          PXGEMS(JLEN,1,INPP)=PXGEMS(JLEN,1,INPP) + &
           &    ZCOL*PWAK(JLEN,1,IAK) 
        ENDDO
        ! A priori profile avalailable
        IF ( MAXVAL(PAPAK(JLEN,1,1:IMXKAK)) > 0.0 ) THEN 
          ZDPSUM = (ZPRESO(JLEN,IMXKAK+1)-ZPRESO(JLEN,1)) * ZRGI
        ENDIF
        PXGEMS(JLEN,1,INPP)=PXGEMS(JLEN,1,INPP) / ZDPSUM 
      ENDDO

      DEALLOCATE(ZGEMSMODEL,ZGEMS_AK)
      DEALLOCATE(ZGEMSMODEL5)
    ENDIF
  ENDIF
ENDDO

DEALLOCATE(ILEVB,LLBELO,LLBELS,LLBLOW,LLBLES,ZLNPRESO)
DEALLOCATE(ZLNPRESO)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GHG_AK_TL',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE GHG_AK_TL
