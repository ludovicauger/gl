SUBROUTINE GRG_AK_AD(KFLEVG,KPPM,KDLEN,KLEN,KDCOUNT,KGRIBC,KCOUNT,&
 & KAK,PWAK,PRESO,PXP,PXPD,YDGP_AD,&
 & KDPP,PXGEMS,&
 & PRESH5,PRESF5,PXP5,PXPD5,YDGP5)  

!**** GRG_AK_AD - Adjoint of Observation operator for CHEM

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
!           PRESO   : Output PRESSURES (ak pressures)           (INPUT)
!           PXP     : GRADIENT WITH RESPECT TO PXP5             (INOUT)
!           PXPD    : ..................                        (INOUT)
!           KDPP    : Number of fields, dimension of PXPP
!           PXGEMS   : CHEM layer value                           (INOUT)
!           PRESH5  : HALF LEVEL PRESSURES                      (INPUT)
!           PRESF5  : FULL LEVEL PRESSURES                      (INPUT)
!           PXP5    : INTERMEDIATE ARRAY                        (INPUT)
!           PXPD5   : ..................                        (INPUT)


!        GRG_AK_AD IS CALLED FROM HOPAD

!**   METHOD
!     ------

!        CALL TO PPPWCAD POST-PROCESSING ROUTINE

!**   EXTERNALS
!     ---------

!        PPFLEV  - FIND PRESSURE LEVEL UNDER SPECIFIED PRESSURES
!        PPPWCAD - Calculate columns above model levels

!**   AUTHOR  
!     ------
!     A.Dethof    22-Feb-2006: Adjoint of obs operator for CHEM variables 
!                              using averaging kernels

!**   MODIFICATIONS
!     -------------
!     A.Inness    13-Oct-2009: Include apriori profile
!     A.Inness    21-Jan-2013: Add CHEM fields
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     A. Geer     29-Dec-2015    OOPS cleaning: remove GEMSPROF and GFL references

!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE PARCMA   , ONLY : JPMX_AK
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULERR
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEVG
INTEGER(KIND=JPIM),INTENT(IN)    :: KPPM
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDCOUNT
INTEGER(KIND=JPIM),INTENT(IN)    :: KGRIBC
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOUNT(KDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KAK(KDLEN,KDCOUNT)  
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWAK(KDLEN,KDCOUNT,JPMX_AK) 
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

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM), ALLOCATABLE :: ILEVB(:,:,:)
LOGICAL, ALLOCATABLE :: LLBELO(:,:),LLBLOW(:),LLBELS(:,:),LLBLES(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZLNPRESO(:,:)

REAL(KIND=JPRB), ALLOCATABLE :: ZGEMSMODEL(:,:),ZGEMSMODEL5(:,:),ZGEMS_AK(:,:)
REAL(KIND=JPRB):: ZPRESO(KDLEN,JPMX_AK),ZCOL(KDLEN,JPMX_AK)

INTEGER(KIND=JPIM) :: JGEMS,JLEN,JCHEM
INTEGER(KIND=JPIM) :: ILEN,IMXCNT,IMXKAK,INPP,IAK
INTEGER(KIND=JPIM) :: JLEVP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "pppwcad.intfb.h"
#include "ppflev.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GRG_AK_AD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*    1.  PREPARATION
!*    1.1 MAX. NO. OF LEVELS/obs

ILEN   = KLEN
IMXCNT = MAXVAL(KCOUNT(1:ILEN))
IF(IMXCNT > 1) THEN
  WRITE(NULERR,*) 'GRG_AK_AD: ROUTINE DOES NOT WORK FOR IMXCNT>1. IMXCNT=',IMXCNT
  CALL ABOR1('GRG_AK_AD: ROUTINE DOES NOT WORK FOR IMXCNT>1.')
ENDIF
IMXKAK=MAXVAL(KAK(1:ILEN,1:IMXCNT))

INPP=0

!*    1.2 FIND OUT PRESSURE LEVEL BELOW SPECIFIED (OBSERVED) PRESSURES

ALLOCATE(ILEVB(KDLEN,IMXKAK,KPPM))
ALLOCATE(LLBELO(KDLEN,IMXKAK))
ALLOCATE(LLBELS(KDLEN,IMXKAK))
ALLOCATE(LLBLOW(IMXKAK))
ALLOCATE(LLBLES(IMXKAK))
ALLOCATE(ZLNPRESO(KDLEN,IMXKAK))

ZPRESO(:,:)=0.0_JPRB
ZLNPRESO(:,:)=0.0_JPRB

!  ZPRESO_AK(:,:)=PRESO(:,ICOUNT,:)
ZPRESO(1:ILEN,1:IMXKAK)=PRESO(1:ILEN,1,1:IMXKAK)

CALL PPFLEV(KDLEN,1,ILEN,KFLEVG,IMXKAK,KPPM,&
 & ZPRESO,PRESH5,PRESF5,&
 & ILEVB,&
 & LLBELO,LLBELS,LLBLOW,LLBLES)  

!*    1.3 LN(P)

DO JLEVP=1,IMXKAK
  ZLNPRESO(1:ILEN,JLEVP) = LOG(ZPRESO(1:ILEN,JLEVP))
ENDDO
  
!*    2. CHEM variables:
!        Interpolate model values to averaging kernel  pressures 
!        and calculate model equivalent of obs as SUM(pchem*wak)

DO JGEMS=1,YDGP5%NGEMS
  IF(YDGP5%GEMS_IGRIB(JGEMS)==KGRIBC) THEN
    IF(INPP+1 > KDPP) CALL ABOR1('PPOBSAAD: KDPP EXCEEDED, CHEM')
    INPP=INPP+1
    ALLOCATE(ZGEMSMODEL(KDLEN,KFLEVG))
    ALLOCATE(ZGEMSMODEL5(KDLEN,KFLEVG))
    ALLOCATE(ZGEMS_AK(KDLEN,IMXKAK))
    DO JLEN=1,ILEN
      ZGEMSMODEL(JLEN,:)=0.0_JPRB
      ZGEMSMODEL5(JLEN,1:KFLEVG)=YDGP5%GEMS(JLEN,1:KFLEVG,IH,JGEMS)
    ENDDO

    ZCOL(:,:)=0.0_JPRB
    ZGEMS_AK(:,:)=0.0_JPRB
    DO IAK=IMXKAK,1,-1
      DO JLEN=1,ILEN     ! loop over observations  (header entries)
        ZCOL(JLEN,IAK)= ZCOL(JLEN,IAK) &
         & + PWAK(JLEN,1,IAK)*PXGEMS(JLEN,1,INPP)
        IF (IAK == 1) THEN
          ZGEMS_AK(JLEN,IAK)=ZGEMS_AK(JLEN,IAK)+ZCOL(JLEN,IAK)
        ELSE
          ZGEMS_AK(JLEN,IAK)=ZGEMS_AK(JLEN,IAK)+ZCOL(JLEN,IAK)
          ZGEMS_AK(JLEN,IAK-1)=ZGEMS_AK(JLEN,IAK-1)-ZCOL(JLEN,IAK)
        ENDIF
      ENDDO
    ENDDO

    CALL PPPWCAD(KDLEN,1,ILEN,KFLEVG,IMXKAK,1,KPPM,ILEVB,&
     & PRESO,ZLNPRESO,LLBELS,LLBLES,&
     & PXP,PXPD,ZGEMSMODEL,&
     & ZGEMS_AK,&
     & PXP5,PXPD5,ZGEMSMODEL5)  

    DO JLEN=1,ILEN
      YDGP_AD%GEMS(JLEN,1:KFLEVG,IH,JGEMS)=&
      & YDGP_AD%GEMS(JLEN,1:KFLEVG,IH,JGEMS)+ZGEMSMODEL(JLEN,1:KFLEVG)
    ENDDO

    DEALLOCATE(ZGEMSMODEL,ZGEMSMODEL5,ZGEMS_AK)
  ENDIF
ENDDO

DEALLOCATE(ILEVB,LLBELO,LLBELS,LLBLOW,LLBLES)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GRG_AK_AD',1,ZHOOK_HANDLE)
END SUBROUTINE GRG_AK_AD
