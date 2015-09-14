SUBROUTINE ACOS_AK_OP(YDDIMV,KDLEN,KLEN,KDCOUNT,CDPAR,KCOUNT,&
 & KAK,PWAK,PAPAK,PAPTC,PRESO,PRESH5,PRESF5,PXP5,PXPD5,YDGEMSPROF5,&
 & KDPP,PXGEMS)

!**** ACOS_AK_OP - Observation operator for ACOS GOSAT

!     R. Engelen              ECMWF           22-Feb-11

!     PURPOSE
!     -------

!        FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBSERVED.
!        Based on ACOS GOSAT Product User's Guide

!**   INTERFACE
!     ---------

!        CALL ACOS_AK_OP(KDLEN,KLEN,KDCOUNT,CDPAR,KCOUNT,
!    I                  KAK,PWAK,PRESO,PRESH5,PRESF5,PXP5,PXPD5,YDGEMSPROF5,
!    O                  KDPP,PXGEMS)
!     WHERE KDLEN   : FIRST DIMENSION (Observations)            (INPUT)
!           KLEN    : ACTUAL NUMBER OF OBSERVATIONS             (INPUT)
!           KDCOUNT : SECOND DIMENSION (Data/bodies per observation),
!                     =1 for total columns, > 1 for partial columns (INPUT)
!           CDPAR   : PARAMETER FOR POST-PROCESSING             (INPUT)
!           KCOUNT  : COUNTER FOR THE PARTICULAR OBS. PARAMETER (INPUT)
!           KAK     : Number of averaging kernel elements       (INPUT)
!           PWAK    : Weights for averaging kernels             (INPUT)
!           PAPAK   : Apriori values for averaging kernels      (INPUT)
!           PAPTC   : Apriori value for column-averaged mixing ratio      (INPUT)
!           PRESO   : Output PRESSURES (ak pressures)           (INPUT)
!           PRESH5  : HALF LEVEL PRESSURES                      (INPUT)
!           PRESF5  : FULL LEVEL PRESSURES                      (INPUT)
!           PXP5    : INTERMEDIATE ARRAY                        (INPUT)
!           PXPD5   : ..................                        (INPUT)
!           YDGEMSPROF5: GHG AT MODEL FULL LEVELS                (INPUT)
!           KDPP    : Number of fields, dimension of PXPP
!           PXGEMS   : GHG layer value                           (OUTPUT)

!        ACOS_AK_OP IS CALLED FROM HOP

!**   METHOD
!     ------

!        Calculate model total CO2 column (Col)  as:
!        Col_mod=Col_ap + wak*(x_mod-x_ap), where
!        wak= averaging kernel vector (transpose)
!        x_mod, x_ap= model and apriori log(VMR) profiles (vmr has to be in ppm) on ak levels
!        Col_ap= K*SUM(zdp*VMR(x_ap)): apriori total column

!**   EXTERNALS
!     ---------

!        PPFLEV  - FIND PRESSURE LEVEL UNDER SPECIFIED PRESSURES
!        PPQ     - PERFORM VERTICAL INTERPOLATION OF CO FIELD TO
!                  AVERAGING KERNEL LEVELS

!**   AUTHOR
!     ------
!     R.Engelen    22-Feb-2011: Based mopitt_ak_op.F90 to use with
!                              ACOS GOSAT data

!**   MODIFICATIONS
!O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     -------------
!     ------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE PARCMA   , ONLY : JPMX_AK
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF
USE YOMCST   , ONLY : RG, RMD, RMCO2
USE YOMLUN   , ONLY : NULERR
USE YOM_YGFL , ONLY : YGFL
USE TYPE_GEMS_PROFILES, ONLY : TYPE_GEMSPROF

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN
INTEGER(KIND=JPIM),INTENT(IN)    :: KDCOUNT
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDPAR
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOUNT(KDLEN)
INTEGER(KIND=JPIM),INTENT(IN)    :: KAK(KDLEN,KDCOUNT)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWAK(KDLEN,KDCOUNT,JPMX_AK)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPAK(KDLEN,KDCOUNT,JPMX_AK)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPTC(KDLEN,KDCOUNT)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESO(KDLEN,KDCOUNT,JPMX_AK) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESH5(KDLEN,0:YDDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5(KDLEN,YDDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXP5(KDLEN,0:YDDIMV%NFLEVG,YRDIMF%NPPM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXPD5(KDLEN,0:YDDIMV%NFLEVG,YRDIMF%NPPM) 
TYPE (TYPE_GEMSPROF),INTENT(IN)  :: YDGEMSPROF5(KDLEN,YGFL%NGEMS)
INTEGER(KIND=JPIM),INTENT(IN)    :: KDPP
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXGEMS(KDLEN,KDCOUNT,KDPP)

INTEGER(KIND=JPIM), ALLOCATABLE :: ILEVB(:,:,:)
LOGICAL, ALLOCATABLE :: LLBELO(:,:),LLBLOW(:),LLBELS(:,:),LLBLES(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGEMSMODEL5(:,:),ZGEMS_AK5(:,:)
REAL(KIND=JPRB)  :: ZPRESO(KDLEN,JPMX_AK)
REAL(KIND=JPRB)  :: ZAPAK(KDLEN,JPMX_AK)

INTEGER(KIND=JPIM) :: JGEMS,JGHG,JLEN
INTEGER(KIND=JPIM) :: ILEN,IMXCNT,IMXKAK,INPP,IAK
LOGICAL, DIMENSION(YGFL%NGHG) :: LLGHG
REAL(KIND=JPRB) :: ZRGI,ZMMR2VMRCO2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "ppflev.intfb.h"
#include "ppq.intfb.h"
!     ------------------------------------------------------------------
!*    1.  PREPARATION
!*    1.1 MAX. NO. OF LEVELS/obs

IF (LHOOK) CALL DR_HOOK('ACOS_AK_OP',0,ZHOOK_HANDLE)
ASSOCIATE(NGEMS=>YGFL%NGEMS, NGHG=>YGFL%NGHG, YGHG_NL=>YGFL%YGHG_NL, &
 & NPPM=>YRDIMF%NPPM, &
 & NFLEVG=>YDDIMV%NFLEVG)

ZMMR2VMRCO2=RMD/RMCO2
ZRGI=1.0_JPRB/RG

ILEN   = KLEN
IMXCNT = MAXVAL(KCOUNT(1:ILEN))
IF(IMXCNT /= 0) THEN
IF(IMXCNT > 1) THEN
  WRITE(NULERR,*) 'ACOS_AK_OP: ROUTINE DOES NOT WORK FOR IMXCNT>1. IMXCNT=',IMXCNT
  CALL ABOR1('ACOS_AK_OP: ROUTINE DOES NOT WORK FOR IMXCNT>1.')
ENDIF
IMXKAK=MAXVAL(KAK(1:ILEN,1:IMXCNT))

DO JGHG=1,NGHG
  LLGHG(JGHG)=CDPAR == TRIM(YGHG_NL(JGHG)%CNAME)
ENDDO

INPP=0

ALLOCATE(ILEVB(KDLEN,IMXKAK,NPPM))
ALLOCATE(LLBELO(KDLEN,IMXKAK))
ALLOCATE(LLBELS(KDLEN,IMXKAK))
ALLOCATE(LLBLOW(IMXKAK))
ALLOCATE(LLBLES(IMXKAK))

!*    1.2 FIND OUT MODEL PRESSURE LEVEL BELOW SPECIFIED (averaging kernel) PRESSURES

ZPRESO(:,:)=PRESO(:,1,:)
ZPRESO(1:ILEN,1:IMXKAK)=PRESO(1:ILEN,1,1:IMXKAK)

CALL PPFLEV(KDLEN,1,ILEN,NFLEVG,IMXKAK,NPPM,ZPRESO,PRESH5,PRESF5,ILEVB,&
 & LLBELO,LLBELS,LLBLOW,LLBLES)

!*    2. Convert model CO2 values to VMR, interpolate model CO2 profile to
!        averaging kernel pressure levels and calculate model total column
!        CO2 field using ACOS AKs

! Loop over AK values in case tehre are NULL values
DO JLEN=1,ILEN     ! loop over observations  (header entries)
  DO IAK=1,KAK(JLEN,1)
   IF(PAPAK(JLEN,1,IAK) > 0.0) THEN
     ZAPAK(JLEN,IAK)=PAPAK(JLEN,1,IAK)!*ZMMR2VMRCO2
   ELSE
     ZAPAK(JLEN,IAK)=PAPAK(JLEN,1,IAK-1)!*ZMMR2VMRCO2
   ENDIF
  ENDDO
ENDDO

JGHG=0
DO JGEMS=1,NGEMS
  IF(YDGEMSPROF5(1,JGEMS)%CSPECIES=='GHG') THEN
    JGHG=JGHG+1
    IF(LLGHG(JGHG)) THEN
      IF(INPP+1 > KDPP) CALL ABOR1('ACOS_AK_OP: KDPP EXCEEDED, GHG')
      INPP=INPP+1
      ALLOCATE(ZGEMSMODEL5(KDLEN,0:NFLEVG))
      ALLOCATE(ZGEMS_AK5(KDLEN,IMXKAK))
      DO JLEN=1,ILEN
        ZGEMSMODEL5(JLEN,1:NFLEVG)= &
         & YDGEMSPROF5(JLEN,JGEMS)%MODELPROF(1:NFLEVG)*ZMMR2VMRCO2
        ZGEMSMODEL5(JLEN,0)= YDGEMSPROF5(JLEN,JGEMS)%MODELPROF(1)*ZMMR2VMRCO2
      ENDDO

!*    2.1 Model CO2 VMR profile interpolated to AK pressures
!         (this works only for total column CO2 data at the moment (ICOUNT=1).
!         If there are partial columns with averaging kernels ppq will
!         have to be called several times or rewritten)

      CALL PPQ(KDLEN,1,ILEN,NFLEVG,IMXKAK,1,NPPM,ILEVB, ZPRESO,LLBELO,LLBLOW,&
       & PXP5,PXPD5,ZGEMSMODEL5, ZGEMS_AK5)

      PXGEMS(:,:,:)=0.0_JPRB
      DO JLEN=1,ILEN     ! loop over observations  (header entries)
        DO IAK=1,IMXKAK
          IF(IAK <= KAK(JLEN,1)) THEN
            PXGEMS(JLEN,1,INPP)=PXGEMS(JLEN,1,INPP) + &
              &  PWAK(JLEN,1,IAK)*(ZGEMS_AK5(JLEN,IAK)-ZAPAK(JLEN,IAK))
!        print*,'ACOS:',IAK,KAK(JLEN,1),PWAK(JLEN,1,IAK),ZGEMS_AK5(jlen,IAK)*1.0e6,ZAPAK(JLEN,IAK)*1.0e6
          ENDIF
        ENDDO
!        print*,'ACOS TC:',PXGEMS(JLEN,1,INPP),PAPTC(JLEN,1)
        PXGEMS(JLEN,1,INPP) = PXGEMS(JLEN,1,INPP)+PAPTC(JLEN,1)
      ENDDO
      DEALLOCATE(ZGEMSMODEL5,ZGEMS_AK5)
    ENDIF
  ENDIF
ENDDO

DEALLOCATE(ILEVB,LLBELO,LLBELS,LLBLOW,LLBLES)

ENDIF
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ACOS_AK_OP',1,ZHOOK_HANDLE)

END SUBROUTINE ACOS_AK_OP
