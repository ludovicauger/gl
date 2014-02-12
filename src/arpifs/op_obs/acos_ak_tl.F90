SUBROUTINE ACOS_AK_TL(KDLEN,KLEN,KDCOUNT,CDPAR,KCOUNT,&
 & KAK,PWAK,PAPAK,PRESO,PXP,PXPD,YDGEMSPROF,&
 & KDPP,PXGEMS, &
 & PRESH5,PRESF5,PXP5,PXPD5,YDGEMSPROF5)  

!**** ACOS_AK_TL - Observation operator for ACOS GOSAT
!                 Tangent linear version.

!     R. Engelen              ECMWF           13-Apr-2011

!     PURPOSE
!     -------

!        FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBSERVED.

!**   INTERFACE
!     ---------

!        CALL ACOS_AK_TL(KDLEN,KLEN,KDCOUNT,CDPAR,KCOUNT,
!    I                  KAK,PWAK,PRESO,PXP,PXPD,YDGEMSPROF,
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
!       PXGEMS   : GRG layer value                                     (OUTPUT)
!       PRESH5  : HALF LEVEL PRESSURES                                (INPUT)
!       PRESF5  : FULL LEVEL PRESSURES                                (INPUT)
!       PXP5    : INTERMEDIATE ARRAY                                  (INPUT)
!       PXPD5   : ..................                                  (INPUT)
!       YDGEMSPROF5: GEMS species (GHG) AT MODEL FULL LEVELS           (INPUT)

!        ACOS_AK_TL IS CALLED FROM HOPTL

!**   METHOD
!     ------

!        Tangent linear of acos_ak_op. Calculate model total CO2 column (Col)  as:
!        Col_mod=Col_ap + wak*(x_mod-x_ap), where
!        wak= averaging kernel vector (transpose)
!        x_mod, x_ap= model and apriori log(VMR) profiles (vmr has to be in ppm) on ak levels
!        Col_ap= K*SUM(zdp*VMR(x_ap)): apriori total column


!**   EXTERNALS
!     ---------

!        PPFLEV  - FIND PRESSURE LEVEL UNDER SPECIFIED PRESSURES
!        PPQTL   - PERFORM VERTICAL INTERPOLATION OF CO2 FIELD TO
!                  AVERAGING KERNEL LEVEL


!**   AUTHOR  
!     ------
!     R.Engelen    13-Apr-2011: Based on mopitt_ak_tl.F90 to use with  
!                              ACOS GOSAT data

!**   MODIFICATIONS
!     -------------
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE PARCMA    ,ONLY : JPMX_AK
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIMV  , ONLY : NFLEVG   
USE YOMDIMF  , ONLY : NPPM
USE YOMCST   , ONLY : RMD, RMCO2
USE YOMLUN   , ONLY : NULERR

USE YOM_YGFL , ONLY : NGHG,YGHG_NL
USE TYPE_GEMS_PROFILES, ONLY : TYPE_GEMSPROF, NGEMS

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

INTEGER(KIND=JPIM), ALLOCATABLE :: ILEVB(:,:,:)
LOGICAL, ALLOCATABLE :: LLBELO(:,:),LLBLOW(:),LLBELS(:,:),LLBLES(:)

REAL(KIND=JPRB), ALLOCATABLE :: ZGEMSMODEL(:,:),ZGEMSMODEL5(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGEMS_AK(:,:)

REAL(KIND=JPRB) :: ZPRESO(KDLEN,JPMX_AK)

INTEGER(KIND=JPIM) :: JGEMS,JGHG,JLEN
INTEGER(KIND=JPIM) :: ILEN,IMXCNT,IMXKAK,INPP,IAK
LOGICAL, DIMENSION(NGHG) :: LLGHG
REAL(KIND=JPRB) :: ZMMR2VMRCO2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "ppqtl.intfb.h"
#include "ppflev.intfb.h"
!     ------------------------------------------------------------------
!*    1.  PREPARATION
!*    1.1 MAX. NO. OF LEVELS/obs

IF (LHOOK) CALL DR_HOOK('ACOS_AK_TL',0,ZHOOK_HANDLE)

ZMMR2VMRCO2=RMD/RMCO2

ILEN   = KLEN
IMXCNT = MAXVAL(KCOUNT(1:ILEN))
IF(IMXCNT > 1) THEN
  WRITE(NULERR,*) 'ACOS_AK_TL: ROUTINE DOES NOT WORK FOR IMXCNT>1. IMXCNT=',IMXCNT
  CALL ABOR1('ACOS_AK_TL: ROUTINE DOES NOT WORK FOR IMXCNT>1.')
ENDIF

IMXKAK=MAXVAL(KAK(1:ILEN,1:IMXCNT))

DO JGHG=1,NGHG
  LLGHG(JGHG)=CDPAR == TRIM(YGHG_NL(JGHG)%cname)
ENDDO

INPP=0

ALLOCATE(ILEVB(KDLEN,IMXKAK,NPPM))
ALLOCATE(LLBELO(KDLEN,IMXKAK))
ALLOCATE(LLBELS(KDLEN,IMXKAK))
ALLOCATE(LLBLOW(IMXKAK))
ALLOCATE(LLBLES(IMXKAK))

!*    1.2 FIND OUT PRESSURE LEVEL BELOW SPECIFIED (averaging kernel) PRESSURES

ZPRESO(:,:)=0.0_JPRB
ZPRESO(1:ILEN,1:IMXKAK)=PRESO(1:ILEN,1,1:IMXKAK)

CALL PPFLEV(KDLEN,1,ILEN,NFLEVG,IMXKAK,NPPM,ZPRESO,PRESH5,PRESF5, ILEVB,&
 & LLBELO,LLBELS,LLBLOW,LLBLES)  

JGHG=0
DO JGEMS=1,NGEMS
  IF(YDGEMSPROF5(1,JGEMS)%CSPECIES=='GHG') THEN
    JGHG=JGHG+1
    IF(LLGHG(JGHG)) THEN
      IF(INPP+1 > KDPP) CALL ABOR1('ACOS_AK_TL: KDPP EXCEEDED, GHG')
      INPP=INPP+1
      ALLOCATE(ZGEMSMODEL(KDLEN,0:NFLEVG))
      ALLOCATE(ZGEMSMODEL5(KDLEN,0:NFLEVG))
      ALLOCATE(ZGEMS_AK(KDLEN,IMXKAK))
      DO JLEN=1,ILEN
        ZGEMSMODEL(JLEN,0)=0.0_JPRB
        ZGEMSMODEL(JLEN,1:NFLEVG)=YDGEMSPROF(JLEN,JGEMS)%MODELPROF(1:NFLEVG)*ZMMR2VMRCO2
        ZGEMSMODEL5(JLEN,0)=YDGEMSPROF5(JLEN,JGEMS)%MODELPROF(1)*ZMMR2VMRCO2
        ZGEMSMODEL5(JLEN,1:NFLEVG)=YDGEMSPROF5(JLEN,JGEMS)%MODELPROF(1:NFLEVG)*ZMMR2VMRCO2
      ENDDO

! Interpolate CO2 profile to AK pressure levels

!*    2.1 Model CO2 VMR profile interpolated to AK pressures - perturbation
     CALL PPQTL(KDLEN,1,ILEN,NFLEVG,IMXKAK,1,NPPM,ILEVB,&
      & ZPRESO,LLBELO,LLBLOW,&
      & PXP,PXPD,ZGEMSMODEL,&
      & ZGEMS_AK,&
      & PXP5,PXPD5,ZGEMSMODEL5)

!*    2.3 Calculate model total column CO2
!    
      PXGEMS(:,:,:)=0.0_JPRB
      DO JLEN=1,ILEN     ! loop over observations  (header entries)
        DO IAK=1,IMXKAK
          IF(IAK <= KAK(JLEN,1)) THEN
             PXGEMS(JLEN,1,INPP)=PXGEMS(JLEN,1,INPP) + &
              & PWAK(JLEN,1,IAK)*ZGEMS_AK(JLEN,IAK)
          ENDIF
        ENDDO
      ENDDO
      DEALLOCATE(ZGEMSMODEL,ZGEMSMODEL5,ZGEMS_AK)
    ENDIF
  ENDIF
ENDDO

DEALLOCATE(ILEVB,LLBELO,LLBELS,LLBLOW,LLBLES)

IF (LHOOK) CALL DR_HOOK('ACOS_AK_TL',1,ZHOOK_HANDLE)

END SUBROUTINE ACOS_AK_TL
