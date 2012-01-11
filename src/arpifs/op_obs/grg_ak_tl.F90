SUBROUTINE GRG_AK_TL(KDLEN,KLEN,KDCOUNT,CDPAR,KCOUNT,&
 & KAK,PWAK,PRESO,PXP,PXPD,YDGEMSPROF,&
 & KDPP,PXGEMS, &
 & PRESH5,PRESF5,PXP5,PXPD5,YDGEMSPROF5,PNO2,PNO25)  

!**** GRG_AK_TL - Observation operator for GRG based on ppobsatl.F90
!                 Tangent linear version.

!     A. Dethof              ECMWF           22-Feb-2006

!     PURPOSE
!     -------

!        FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBSERVED.

!**   INTERFACE
!     ---------

!        CALL GRG_AK_TL(KDLEN,KLEN,KDCOUNT,CDPAR,KCOUNT,
!    I                  KAK,PWAK,PRESO,PXP,PXPD,YDGEMSPROF,
!    O                  KDPP,PXGEMS, &
!    R                  PRESH5,PRESF5,PXP5,PXPD5,YDGEMSPROF5,PNO2,PNO25)
! WHERE KDLEN   : FIRST DIMENSION (Observations)                      (INPUT)
!       KLEN    : ACTUAL NUMBER OF OBSERVATIONS                       (INPUT)
!       KDCOUNT : SECOND DIMENSION (Data)                             (INPUT)
!       CDPAR   : PARAMETER FOR POST-PROCESSING                       (INPUT)
!       KCOUNT  : COUNTER FOR THE PARTICULAR OBS. PARAMETER           (INPUT)
!       KAK     : Number of averaging kernel elements                 (INPUT)
!       PWAK    : Weights for averaging kernels                       (INPUT)
!       PRESO   : Perturb in Output PRESSURES (ak pressures)          (INPUT)
!       PXP     : Perturb in INTERMEDIATE ARRAY                       (INPUT)
!       PXPD    : Perturb in ..................                       (INPUT)
!       YDGEMSPROF: Perturb in GEMS species (GRG) AT MODEL FULL LEVELS (INPUT)
!       KDPP    : Number of fields, dimension of PXPP.
!       PXGEMS   : GRG layer value                                     (OUTPUT)
!       PRESH5  : HALF LEVEL PRESSURES                                (INPUT)
!       PRESF5  : FULL LEVEL PRESSURES                                (INPUT)
!       PXP5    : INTERMEDIATE ARRAY                                  (INPUT)
!       PXPD5   : ..................                                  (INPUT)
!       YDGEMSPROF5: GEMS species (GRG) AT MODEL FULL LEVELS           (INPUT)
!       PNO2    : Perturb in NO2 (optional)                           (INPUT)
!       PNO25   : NO2 (optional)                                      (INPUT)

!        GRG_AK_TL IS CALLED FROM HOPTL

!**   METHOD
!     ------

!        CALL TO PPPWCTL POST-PROCESSING ROUTINE

!**   EXTERNALS
!     ---------

!        PPFLEV  - FIND PRESSURE LEVEL UNDER SPECIFIED PRESSURES
!        PPPWCTL - CALCULATE Columns above model levels

!**   AUTHOR  
!     ------
!     A.Dethof    22-Feb-2006: Obs operator for GRG variables 
!                              using averaging kernels

!**   MODIFICATIONS
!     -------------
!     A.Inness    13-Oct-2009: Include apriori profile
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE PARCMA    ,ONLY : JPMX_AK
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPPM
USE YOMLUN   , ONLY : NULERR

USE YOM_YGFL , ONLY : NGRG,YGRG_NL
USE TYPE_GEMS_PROFILES

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDCOUNT
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDPAR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOUNT(KDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KAK(KDLEN,KDCOUNT)  
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWAK(KDLEN,KDCOUNT,JPMX_AK) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESO(KDLEN,KDCOUNT,JPMX_AK) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXP(KDLEN,0:NFLEVG,NPPM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXPD(KDLEN,0:NFLEVG,NPPM) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDPP
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXGEMS(KDLEN,KDCOUNT,KDPP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESH5(KDLEN,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5(KDLEN,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXP5(KDLEN,0:NFLEVG,NPPM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXPD5(KDLEN,0:NFLEVG,NPPM)
TYPE (TYPE_GEMSPROF),INTENT(IN)  :: YDGEMSPROF(KDLEN,NGEMS)
TYPE (TYPE_GEMSPROF),INTENT(IN)  :: YDGEMSPROF5(KDLEN,NGEMS)
REAL(KIND=JPRB)   ,INTENT(IN), OPTIONAL:: PNO2(KDLEN,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN), OPTIONAL:: PNO25(KDLEN,0:NFLEVG)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM), ALLOCATABLE :: ILEVB(:,:,:)
LOGICAL, ALLOCATABLE :: LLBELO(:,:),LLBLOW(:),LLBELS(:,:),LLBLES(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZLNPRESO(:,:)

REAL(KIND=JPRB), ALLOCATABLE :: ZGEMSMODEL(:,:),ZGEMSMODEL5(:,:),ZGEMS_AK(:,:)

REAL(KIND=JPRB) :: ZPRESO(KDLEN,JPMX_AK),ZCOL

LOGICAL :: LLNO2
INTEGER(KIND=JPIM) :: JGEMS,JGRG,JLEN
INTEGER(KIND=JPIM) :: ILEN,IMXCNT,IMXKAK,INPP,IND_NOX,IAK
INTEGER(KIND=JPIM) :: JLEVP
LOGICAL, DIMENSION(NGRG) :: LLGRG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "pppwctl.intfb.h"
#include "ppflev.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GRG_AK_TL',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*    1.  PREPARATION
!*    1.1 MAX. NO. OF LEVELS/obs

ILEN   = KLEN
IMXCNT = MAXVAL(KCOUNT(1:ILEN))
IF(IMXCNT == 0) GOTO 9
IF(IMXCNT > 1) THEN
  WRITE(NULERR,*) 'GRG_AK_TL: ROUTINE DOES NOT WORK FOR IMXCNT>1. IMXCNT=',IMXCNT
  CALL ABOR1('GRG_AK_TL: ROUTINE DOES NOT WORK FOR IMXCNT>1.')
ENDIF
IMXKAK=MAXVAL(KAK(1:ILEN,1:IMXCNT))

LLNO2=.FALSE.
IF(PRESENT(PNO25)) LLNO2=.TRUE.

DO JGRG=1,NGRG
  LLGRG(JGRG)=CDPAR == TRIM(YGRG_NL(JGRG)%cname)
  IF(LLNO2) THEN
    IF(TRIM(YGRG_NL(JGRG)%cname) =='NOX') IND_NOX=JGRG
    IF (IND_NOX==-1) THEN
      WRITE(NULERR,*) 'GRG_AK_TL: PROBLEM WITH NOX OPERATOR. NOX FIELD NEEDED BUT DOES NOT EXIST.'
      CALL ABOR1('GRG_AK_TL: PROBLEM WITH NOX OPERATOR. NOX FIELD DOES NOT EXIST')
    ENDIF
  ENDIF
ENDDO

INPP=0

ALLOCATE(ILEVB(KDLEN,IMXKAK,NPPM))
ALLOCATE(LLBELO(KDLEN,IMXKAK))
ALLOCATE(LLBELS(KDLEN,IMXKAK))
ALLOCATE(LLBLOW(IMXKAK))
ALLOCATE(LLBLES(IMXKAK))
ALLOCATE(ZLNPRESO(KDLEN,IMXKAK))

!*    1.2 FIND OUT PRESSURE LEVEL BELOW SPECIFIED (OBSERVED) PRESSURES

ZPRESO(:,:)=0.0_JPRB
ZLNPRESO(:,:)=0.0_JPRB

!  ZPRESO_AK(:,:)=PRESO(:,ICOUNT,:)
ZPRESO(1:ILEN,1:IMXKAK)=PRESO(1:ILEN,1,1:IMXKAK)

CALL PPFLEV(KDLEN,1,ILEN,NFLEVG,IMXKAK,&
 & ZPRESO,PRESH5,PRESF5,&
 & ILEVB,&
 & LLBELO,LLBELS,LLBLOW,LLBLES)  

!*    1.3 LN(P)

DO JLEVP=1,IMXKAK
  ZLNPRESO(1:ILEN,JLEVP) = LOG(ZPRESO(1:ILEN,JLEVP))
ENDDO

!*    2. GRG variables:
!        Interpolate model values to averaging kernel  pressures 
!        and calculate model equivalent of obs as SUM(pgrg*wak)

JGRG=0
DO JGEMS=1,NGEMS
  IF(YDGEMSPROF5(1,JGEMS)%CSPECIES=='GRG') THEN
    JGRG=JGRG+1
    IF(LLGRG(JGRG)) THEN
      IF(INPP+1 > KDPP) CALL ABOR1('PPOBSA: KDPP EXCEEDED, GRG')
      INPP=INPP+1
      ALLOCATE(ZGEMSMODEL(KDLEN,0:NFLEVG))
      ALLOCATE(ZGEMSMODEL5(KDLEN,0:NFLEVG))
      ALLOCATE(ZGEMS_AK(KDLEN,IMXKAK))
      IF(LLNO2.AND.JGRG==IND_NOX) THEN
        DO JLEN=1,ILEN
          ZGEMSMODEL(JLEN,0)=0.0_JPRB
          ZGEMSMODEL(JLEN,1:NFLEVG)=PNO2(JLEN,1:NFLEVG)
          ZGEMSMODEL5(JLEN,0:NFLEVG)=PNO25(JLEN,0:NFLEVG)
        ENDDO
      ELSE
        DO JLEN=1,ILEN
          ZGEMSMODEL(JLEN,0)=0.0_JPRB
          ZGEMSMODEL(JLEN,1:NFLEVG)=YDGEMSPROF(JLEN,JGEMS)%MODELPROF(:)
          ZGEMSMODEL5(JLEN,0)=YDGEMSPROF5(JLEN,JGEMS)%MODELPROF(1)
          ZGEMSMODEL5(JLEN,1:NFLEVG)=YDGEMSPROF5(JLEN,JGEMS)%MODELPROF(:)
        ENDDO
      ENDIF

      CALL PPPWCTL(KDLEN,1,ILEN,NFLEVG,IMXKAK,1,ILEVB,&
       & PRESO,ZLNPRESO,LLBELS,LLBLES,&
       & PXP,PXPD,ZGEMSMODEL,&
       & ZGEMS_AK,&
       & PXP5,PXPD5,ZGEMSMODEL5)  

      PXGEMS(:,:,:)=0.0_JPRB
      DO IAK=1,IMXKAK
        DO JLEN=1,ILEN     ! loop over observations  (header entries)
          IF (IAK == 1) THEN
            ZCOL=ZGEMS_AK(jlen,IAK)
          ELSE
            ZCOL=ZGEMS_AK(jlen,IAK)-ZGEMS_AK(jlen,IAK-1)
          ENDIF

          PXGEMS(JLEN,1,INPP)=PXGEMS(JLEN,1,INPP) + &
           &    ZCOL*PWAK(JLEN,1,IAK)
        ENDDO
      ENDDO

      DEALLOCATE(ZGEMSMODEL,ZGEMS_AK)
      DEALLOCATE(ZGEMSMODEL5)
    ENDIF
  ENDIF
ENDDO

DEALLOCATE(ILEVB,LLBELO,LLBELS,LLBLOW,LLBLES,ZLNPRESO)

9 CONTINUE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GRG_AK_TL',1,ZHOOK_HANDLE)
END SUBROUTINE GRG_AK_TL
