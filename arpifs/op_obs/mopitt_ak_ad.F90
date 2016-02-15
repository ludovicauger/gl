SUBROUTINE MOPITT_AK_AD(KFLEVG,KPPM,KDLEN,KLEN,KDCOUNT,KGRIBC,KCOUNT,&
 & KAK,PWAK,PAPAK,PRESO,PXP,PXPD,YDGP_AD,&
 & KDPP,PXGEMS,&
 & PRESH5,PRESF5,PXP5,PXPD5,YDGP5)  

!****MOPITT_AK_AD - Adjoint of Observation operator for MOPITT V4

!     A. Dethof              ECMWF           22-Feb-06

!     PURPOSE
!     -------

!        FIND OUT A GRADIENT WITH RESPECT TO POST-PROCESSED VALUES.

!**   INTERFACE
!     ---------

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
!           KDPP    : Number of fields, dimension of PXPP
!           PXGEMS   : CHEM layer value                           (INOUT)
!           PRESH5  : HALF LEVEL PRESSURES                      (INPUT)
!           PRESF5  : FULL LEVEL PRESSURES                      (INPUT)
!           PXP5    : INTERMEDIATE ARRAY                        (INPUT)
!           PXPD5   : ..................                        (INPUT)



!       MOPITT_AK_AD IS CALLED FROM HOPAD

!**   METHOD
!     ------

!        Adjoint of mopitt_ak_op. Calculate model total CO column (Col)  as:
!        Col_mod=Col_ap + wak*(x_mod-x_ap), where
!        wak= averaging kernel vector (transpose)
!        x_mod, x_ap= model and apriori log(VMR) profiles (vmr has to be in ppb) on ak levels
!        Col_ap= K*SUM(zdp*VMR(x_ap)): apriori total column
!        ZK=2.12E13(mol/cm2)/(hPa ppb)=9.858e-11(kg/m2)/(Pa ppb)
!        Retrieval pressure grid is 100, 200, 300, 400, 500 ,600, 700, 800, 900, psurf
!        Fewer levels if psurf<900 hPa.


!**   EXTERNALS
!     ---------

!        PPFLEV  - FIND PRESSURE LEVEL UNDER SPECIFIED PRESSURES
!        PPQ     - PERFORM VERTICAL INTERPOLATION OF CO FIELD TO
!                  AVERAGING KERNEL LEVEL
!        PPQAD   - PERFORM VERTICAL INTERPOLATION OF CO FIELD TO
!                  AVERAGING KERNEL LEVEL

!**   AUTHOR  
!     ------
!     A.Dethof    18-Nov-2009: Copy of grg_ak_ad.F90 to use with  
!                              MOPITT V4 data

!**   MODIFICATIONS
!     -------------
!     A.Inness    21-Jan-2013: Add CHEM fields
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     A. Geer     29-Dec-2015    OOPS cleaning: remove GEMSPROF and GFL references

!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE PARCMA   , ONLY : JPMX_AK
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RMD, RMCO
USE YOMLUN   , ONLY : NULERR
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEVG
INTEGER(KIND=JPIM),INTENT(IN)    :: KPPM
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM) ,INTENT(IN)   :: KDCOUNT
INTEGER(KIND=JPIM),INTENT(IN)    :: KGRIBC
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOUNT(KDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KAK(KDLEN,KDCOUNT)  
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWAK(KDLEN,KDCOUNT,JPMX_AK) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPAK(KDLEN,KDCOUNT,JPMX_AK)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESO(KDLEN,KDCOUNT,JPMX_AK) 
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PXP(KDLEN,0:KFLEVG,KPPM)
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PXPD(KDLEN,0:KFLEVG,KPPM)
INTEGER(KIND=JPIM),INTENT(IN)    :: KDPP
REAL(KIND=JPRB)   ,INTENT(INOUT)   :: PXGEMS(KDLEN,KDCOUNT,KDPP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESH5(KDLEN,0:KFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5(KDLEN,KFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXP5(KDLEN,0:KFLEVG,KPPM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXPD5(KDLEN,0:KFLEVG,KPPM)
TYPE (TYPE_GOM_PLUS),INTENT(IN)  :: YDGP5
TYPE (TYPE_GOM_PLUS),INTENT(INOUT)  :: YDGP_AD


INTEGER(KIND=JPIM), ALLOCATABLE :: ILEVB(:,:,:)
LOGICAL, ALLOCATABLE :: LLBELO(:,:),LLBLOW(:),LLBELS(:,:),LLBLES(:)

REAL(KIND=JPRB), ALLOCATABLE :: ZGEMSMODEL(:,:),ZGEMSMODEL5(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGEMS_AK(:,:),ZGEMS_AK5(:,:)
REAL(KIND=JPRB):: ZPRESO(KDLEN,JPMX_AK)

INTEGER(KIND=JPIM) :: JGEMS,JLEN, JCHEM
INTEGER(KIND=JPIM) :: ILEN,IMXCNT,IMXKAK,INPP,IAK
INTEGER(KIND=JPIM) :: JLEVP
REAL(KIND=JPRB) :: ZMMR2VMRCO

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "ppq.intfb.h"
#include "ppqad.intfb.h"
#include "ppflev.intfb.h"
!     ------------------------------------------------------------------
!*    1.  PREPARATION
!*    1.1 MAX. NO. OF LEVELS/obs

IF (LHOOK) CALL DR_HOOK('MOPITT_AK_AD',0,ZHOOK_HANDLE)

ZMMR2VMRCO=RMD/RMCO*1.E9

ILEN   = KLEN
IMXCNT = MAXVAL(KCOUNT(1:ILEN))
IF(IMXCNT > 1) THEN
  WRITE(NULERR,*) 'MOPITT_AK_AD: ROUTINE DOES NOT WORK FOR IMXCNT>1.  IMXCNT=',IMXCNT
  CALL ABOR1('MOPITT_AK_AD: ROUTINE DOES NOT WORK FOR IMXCNT>1.')
ENDIF

ZPRESO(:,:)=PRESO(:,1,:)
IMXKAK=MAXVAL(KAK(1:ILEN,1:IMXCNT))

INPP=0

!*    1.2 FIND OUT PRESSURE LEVEL BELOW SPECIFIED (OBSERVED) PRESSURES

ALLOCATE(ILEVB(KDLEN,IMXKAK,KPPM))
ALLOCATE(LLBELO(KDLEN,IMXKAK))
ALLOCATE(LLBELS(KDLEN,IMXKAK))
ALLOCATE(LLBLOW(IMXKAK))
ALLOCATE(LLBLES(IMXKAK))

CALL PPFLEV(KDLEN,1,ILEN,KFLEVG,IMXKAK,KPPM,&
 & ZPRESO,PRESH5,PRESF5,&
 & ILEVB,&
 & LLBELO,LLBELS,LLBLOW,LLBLES)  

!*    2. CHEM variables:
!        Interpolate model values to averaging kernel  pressures 
!        and calculate model equivalent of obs as SUM(pchem*wak)

DO JGEMS=1,YDGP5%NGEMS
  IF(YDGP5%GEMS_IGRIB(JGEMS)==KGRIBC) THEN
    IF(INPP+1 > KDPP) CALL ABOR1('MOPITT_AK_AD: KDPP EXCEEDED, CHEM')
    INPP=INPP+1

    ALLOCATE(ZGEMSMODEL(KDLEN,KFLEVG))
    ALLOCATE(ZGEMSMODEL5(KDLEN,KFLEVG))
    ALLOCATE(ZGEMS_AK(KDLEN,IMXKAK))
    ALLOCATE(ZGEMS_AK5(KDLEN,IMXKAK))
    DO JLEN=1,ILEN
      ZGEMSMODEL(JLEN,:)=0.0_JPRB
      ZGEMSMODEL5(JLEN,1:KFLEVG)=YDGP5%GEMS(JLEN,1:KFLEVG,IH,JGEMS)*ZMMR2VMRCO
      DO JLEVP=1,KFLEVG
        IF(ZGEMSMODEL5(JLEN,JLEVP) <= 0._JPRB) ZGEMSMODEL5(JLEN,JLEVP) =ZGEMSMODEL5(JLEN,JLEVP-1)
      ENDDO
    ENDDO
    WHERE(ZGEMSMODEL5(1:ILEN,1:KFLEVG) <= 0.1_JPRB) ZGEMSMODEL5 = 0.1_JPRB

!Trajectory
!*    2.1 Model CO VMR profile interpolated to AK pressures - trajectory
    CALL PPQ(KDLEN,1,ILEN,KFLEVG,IMXKAK,1,KPPM,ILEVB,&
     & ZPRESO,LLBELO,LLBLOW,&
     & PXP5,PXPD5,ZGEMSMODEL5,&
     & ZGEMS_AK5)

!Gradient
!*    2.3 Calculate model total column CO
    ZGEMS_AK(:,:)=0.0_JPRB
    DO JLEN=1,ILEN     ! loop over observations  (header entries)
      DO IAK=1,IMXKAK
        IF(IAK <= KAK(JLEN,1)) THEN
          ZGEMS_AK(JLEN,IAK)= ZGEMS_AK(JLEN,IAK) &
           & + PWAK(JLEN,1,IAK)*PXGEMS(JLEN,1,INPP)/(ZGEMS_AK5(JLEN,IAK)*LOG(10._JPRB))
        ENDIF
      ENDDO
    ENDDO

    CALL PPQAD(KDLEN,1,ILEN,KFLEVG,IMXKAK,1,KPPM,ILEVB,&
     & ZPRESO,LLBELO,LLBLOW,&
     & PXP,PXPD,ZGEMSMODEL,&
     & ZGEMS_AK,&
     & PXP5,PXPD5,ZGEMSMODEL5)

    DO JLEN=1,ILEN
      YDGP_AD%GEMS(JLEN,1:KFLEVG,IH,JGEMS)=&
      & YDGP_AD%GEMS(JLEN,1:KFLEVG,IH,JGEMS)+ZGEMSMODEL(JLEN,1:KFLEVG)*ZMMR2VMRCO
    ENDDO

    DEALLOCATE(ZGEMSMODEL,ZGEMS_AK)
    DEALLOCATE(ZGEMSMODEL5,ZGEMS_AK5)
  ENDIF
ENDDO

DEALLOCATE(ILEVB,LLBELO,LLBELS,LLBLOW,LLBLES)

IF (LHOOK) CALL DR_HOOK('MOPITT_AK_AD',1,ZHOOK_HANDLE)
END SUBROUTINE MOPITT_AK_AD
