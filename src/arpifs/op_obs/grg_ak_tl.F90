SUBROUTINE GRG_AK_TL(KFLEVG,KPPM,KDLEN,KLEN,KDCOUNT,KGRIBC,KCOUNT,&
 & KAK,PWAK,PRESO,PXP,PXPD,YDGP_TL,&
 & KDPP,PXGEMS,&
 & PRESH5,PRESF5,PXP5,PXPD5,YDGP5)  

!**** GRG_AK_TL - Observation operator for CHEM based on ppobsatl.F90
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
!    R                  PRESH5,PRESF5,PXP5,PXPD5,YDGEMSPROF5)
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
!       YDGEMSPROF: Perturb in GEMS species (CHEM) AT MODEL FULL LEVELS (INPUT)
!       KDPP    : Number of fields, dimension of PXPP.
!       PXGEMS   : CHEM layer value                                     (OUTPUT)
!       PRESH5  : HALF LEVEL PRESSURES                                (INPUT)
!       PRESF5  : FULL LEVEL PRESSURES                                (INPUT)
!       PXP5    : INTERMEDIATE ARRAY                                  (INPUT)
!       PXPD5   : ..................                                  (INPUT)
!       YDGEMSPROF5: GEMS species (CHEM) AT MODEL FULL LEVELS           (INPUT)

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
!     A.Dethof    22-Feb-2006: Obs operator for CHEM variables 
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXP(KDLEN,0:KFLEVG,KPPM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXPD(KDLEN,0:KFLEVG,KPPM)
INTEGER(KIND=JPIM),INTENT(IN)    :: KDPP
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXGEMS(KDLEN,KDCOUNT,KDPP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESH5(KDLEN,0:KFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5(KDLEN,KFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXP5(KDLEN,0:KFLEVG,KPPM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXPD5(KDLEN,0:KFLEVG,KPPM)
TYPE (TYPE_GOM_PLUS),INTENT(IN)  :: YDGP5
TYPE (TYPE_GOM_PLUS),INTENT(IN)  :: YDGP_TL

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM), ALLOCATABLE :: ILEVB(:,:,:)
LOGICAL, ALLOCATABLE :: LLBELO(:,:),LLBLOW(:),LLBELS(:,:),LLBLES(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZLNPRESO(:,:)

REAL(KIND=JPRB), ALLOCATABLE :: ZGEMSMODEL(:,:),ZGEMSMODEL5(:,:),ZGEMS_AK(:,:)

REAL(KIND=JPRB) :: ZPRESO(KDLEN,JPMX_AK),ZCOL

LOGICAL :: LLFIELD
INTEGER(KIND=JPIM) :: JGEMS,JLEN,JCHEM
INTEGER(KIND=JPIM) :: ILEN,IMXCNT,IMXKAK,INPP,IAK
INTEGER(KIND=JPIM) :: JLEVP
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
IF(IMXCNT > 1) THEN
  WRITE(NULERR,*) 'GRG_AK_TL: ROUTINE DOES NOT WORK FOR IMXCNT>1. IMXCNT=',IMXCNT
  CALL ABOR1('GRG_AK_TL: ROUTINE DOES NOT WORK FOR IMXCNT>1.')
ENDIF
IMXKAK=MAXVAL(KAK(1:ILEN,1:IMXCNT))

INPP=0

ALLOCATE(ILEVB(KDLEN,IMXKAK,KPPM))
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
    IF(INPP+1 > KDPP) CALL ABOR1('PPOBSA: KDPP EXCEEDED, CHEM')
    INPP=INPP+1
    ALLOCATE(ZGEMSMODEL5(KDLEN,KFLEVG))
    ALLOCATE(ZGEMSMODEL(KDLEN,KFLEVG))
    ALLOCATE(ZGEMS_AK(KDLEN,IMXKAK))
    DO JLEN=1,ILEN
      ZGEMSMODEL(JLEN,1:KFLEVG)=YDGP_TL%GEMS(JLEN,1:KFLEVG,IH,JGEMS)
      ZGEMSMODEL5(JLEN,1:KFLEVG)=YDGP5%GEMS(JLEN,1:KFLEVG,IH,JGEMS)
    ENDDO

    CALL PPPWCTL(KDLEN,1,ILEN,KFLEVG,IMXKAK,1,KPPM,ILEVB,&
     & PRESO,ZLNPRESO,LLBELS,LLBLES,&
     & PXP,PXPD,ZGEMSMODEL,&
     & ZGEMS_AK,&
     & PXP5,PXPD5,ZGEMSMODEL5)  

    PXGEMS(:,:,:)=0.0_JPRB
    DO IAK=1,IMXKAK
      DO JLEN=1,ILEN     ! loop over observations  (header entries)
        IF (IAK == 1) THEN
          ZCOL=ZGEMS_AK(JLEN,IAK)
        ELSE
          ZCOL=ZGEMS_AK(JLEN,IAK)-ZGEMS_AK(JLEN,IAK-1)
        ENDIF

        PXGEMS(JLEN,1,INPP)=PXGEMS(JLEN,1,INPP) + &
         &    ZCOL*PWAK(JLEN,1,IAK)
      ENDDO
    ENDDO

    DEALLOCATE(ZGEMSMODEL,ZGEMS_AK)
    DEALLOCATE(ZGEMSMODEL5)
  ENDIF
ENDDO

DEALLOCATE(ILEVB,LLBELO,LLBELS,LLBLOW,LLBLES,ZLNPRESO)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GRG_AK_TL',1,ZHOOK_HANDLE)
END SUBROUTINE GRG_AK_TL
