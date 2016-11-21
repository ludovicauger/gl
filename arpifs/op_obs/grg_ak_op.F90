SUBROUTINE GRG_AK_OP(KFLEVG,KPPM,KDLEN,KLEN,KDCOUNT,KGRIBC,KCOUNT,&
 & KAK,PWAK,PAPAK,PRESO,PRESH5,PRESF5,PXP5,PXPD5,YDGP5,&
 & KDPP,PXGEMS)  

!**** GRG_AK_OP - Observation operator for CHEM based on ppobsa.F90

!     A. Dethof              ECMWF           22-Feb-06

!     PURPOSE
!     -------

!        FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBSERVED.

!**   INTERFACE
!     ---------

!     WHERE KDLEN   : FIRST DIMENSION (Observations)            (INPUT)
!           KLEN    : ACTUAL NUMBER OF OBSERVATIONS             (INPUT)
!           KDCOUNT : SECOND DIMENSION (Data/bodies per observation),
!                     =1 for total columns, > 1 for partial columns (INPUT)
!           CDPAR   : PARAMETER FOR POST-PROCESSING             (INPUT)
!           KCOUNT  : COUNTER FOR THE PARTICULAR OBS. PARAMETER (INPUT)
!           KAK     : Number of averaging kernel elements       (INPUT)
!           PWAK    : Weights for averaging kernels             (INPUT)
!           PAPAK   : Apriori values for averaging kernels      (INPUT)
!           PRESO   : Output PRESSURES (ak pressures)           (INPUT)
!           PRESH5  : HALF LEVEL PRESSURES                      (INPUT)
!           PRESF5  : FULL LEVEL PRESSURES                      (INPUT)
!           PXP5    : INTERMEDIATE ARRAY                        (INPUT)
!           PXPD5   : ..................                        (INPUT)
!           KDPP    : Number of fields, dimension of PXPP
!           PXGEMS   : CHEM layer value                           (OUTPUT)

!        GRG_AK_OP IS CALLED FROM HOP

!**   METHOD
!     ------

!        CALL TO PPPWC POST-PROCESSING ROUTINE

!**   EXTERNALS
!     ---------

!        PPFLEV  - FIND PRESSURE LEVEL UNDER SPECIFIED PRESSURES
!        PPPWC   - CALCULATE columns above model levels

!**   AUTHOR  
!     ------
!     A.Dethof    22-Feb-2006: Obs operator for CHEM variables 
!                              using averaging kernels

!**   MODIFICATIONS
!     -------------
!     A.Inness    13-Oct-2009: Include apriori profile
!     A.Inness    21-Jan-2013: Add CHEM fields
!     A. Geer     29-Dec-2015: OOPS cleaning: remove GEMSPROF and GFL references
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE PARCMA   , ONLY : JPMX_AK
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RG, RMD, RMCO, RMNO2, RMO3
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPAK(KDLEN,KDCOUNT,JPMX_AK)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESO(KDLEN,KDCOUNT,JPMX_AK) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESH5(KDLEN,0:KFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5(KDLEN,KFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXP5(KDLEN,0:KFLEVG,KPPM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXPD5(KDLEN,0:KFLEVG,KPPM)
TYPE (TYPE_GOM_PLUS),INTENT(IN)  :: YDGP5
INTEGER(KIND=JPIM),INTENT(IN)    :: KDPP
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXGEMS(KDLEN,KDCOUNT,KDPP) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM), ALLOCATABLE :: ILEVB(:,:,:)
LOGICAL, ALLOCATABLE :: LLBELO(:,:),LLBLOW(:),LLBELS(:,:),LLBLES(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZLNPRESO(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGEMSMODEL5(:,:),ZGEMS_AK5(:,:)
REAL(KIND=JPRB)  :: ZPRESO(KDLEN,JPMX_AK)

INTEGER(KIND=JPIM) :: JGEMS,JLEN
INTEGER(KIND=JPIM) :: ILEN,IMXCNT,IMXKAK,INPP,IAK
INTEGER(KIND=JPIM) :: JLEVP, JBODY
REAL(KIND=JPRB) :: ZRGI, ZDP,ZVMR2MMR,ZCOL,ZCOL_PRIOR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "pppwc.intfb.h"
#include "ppflev.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GRG_AK_OP',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

ZRGI=1.0_JPRB/RG

!*    1.  PREPARATION
!*    1.1 MAX. NO. OF LEVELS/obs

ILEN   = KLEN
IMXCNT = MAXVAL(KCOUNT(1:ILEN))
IMXKAK=MAXVAL(KAK(1:ILEN,1:IMXCNT))

! Convert volumn mixing ratio to mass mixing ratio
IF(KGRIBC==210123) THEN
  ZVMR2MMR=RMCO/RMD
ELSEIF(KGRIBC==210121) THEN
  ZVMR2MMR=RMNO2/RMD
ELSEIF(KGRIBC==210203) THEN
  ZVMR2MMR=RMO3/RMD
ENDIF

INPP=1

ALLOCATE(ILEVB(KDLEN,IMXKAK,KPPM))
ALLOCATE(LLBELO(KDLEN,IMXKAK))
ALLOCATE(LLBELS(KDLEN,IMXKAK))
ALLOCATE(LLBLOW(IMXKAK))
ALLOCATE(LLBLES(IMXKAK))
ALLOCATE(ZLNPRESO(KDLEN,IMXKAK))
ALLOCATE(ZGEMSMODEL5(KDLEN,KFLEVG))
ALLOCATE(ZGEMS_AK5(KDLEN,IMXKAK))

!*    1.2 Calculate model partial columns for obs operator
PXGEMS(:,:,:)=0.0_JPRB
DO JBODY=1,IMXCNT  !loop over layers/body entries 

  !*    1.2 FIND OUT PRESSURE LEVEL BELOW SPECIFIED (OBSERVED) PRESSURES

  ZPRESO(:,:)=0.0_JPRB
  ZLNPRESO(:,:)=0.0_JPRB
 
  ZPRESO(1:ILEN,1:IMXKAK)=PRESO(1:ILEN,JBODY,1:IMXKAK)

  CALL PPFLEV(KDLEN,1,ILEN,KFLEVG,IMXKAK,KPPM,ZPRESO,PRESH5,PRESF5,ILEVB,&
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
      DO JLEN=1,ILEN
        ZGEMSMODEL5(JLEN,1:KFLEVG)=YDGP5%GEMS(JLEN,1:KFLEVG,IH,JGEMS)
      ENDDO

!Calculate columns above AK pressure levels for CHEM profile
      CALL PPPWC(KDLEN,1,ILEN,KFLEVG,IMXKAK,1,KPPM,ILEVB,&
       & ZPRESO,ZLNPRESO,LLBELS,LLBLES,&
       & PXP5,PXPD5,ZGEMSMODEL5,&
       & ZGEMS_AK5)  

!*    1.3. Calculate model equivalent of observation
      IF (IMXCNT==1) THEN    !total column data with AKs
        DO IAK=1,IMXKAK
          DO JLEN=1,ILEN     ! loop over observations  (header entries)
            IF (IAK == 1) THEN
              ZDP=ZPRESO(JLEN,IAK)
              ZCOL=ZGEMS_AK5(jlen,IAK) 
            ELSE
              ZDP=ZPRESO(JLEN,IAK)-ZPRESO(JLEN,IAK-1)
              ZCOL=ZGEMS_AK5(jlen,IAK)-ZGEMS_AK5(jlen,IAK-1) 
            ENDIF
            PXGEMS(JLEN,1,INPP)=PXGEMS(JLEN,1,INPP) + &
             &    ZCOL*PWAK(JLEN,1,IAK) + &
             &    (1.0_JPRB-PWAK(JLEN,1,IAK))*PAPAK(JLEN,1,IAK) *ZVMR2MMR*(ZDP*ZRGI)
          ENDDO
        ENDDO
      ELSE ! profile data with AKs
        DO IAK=1,IMXKAK  
          DO JLEN=1,ILEN     ! loop over observations  (header entries)
            IF (IAK == 1) THEN
              ZDP=ZPRESO(JLEN,IAK) 
              ZCOL=ZGEMS_AK5(JLEN,IAK) 
            ELSE
              ZDP=ZPRESO(JLEN,IAK)-ZPRESO(JLEN,IAK-1)
              ZCOL=ZGEMS_AK5(JLEN,IAK)-ZGEMS_AK5(JLEN,IAK-1)
            ENDIF
            ZCOL_PRIOR=PAPAK(JLEN,JBODY,IAK)*ZVMR2MMR*(ZDP*ZRGI)
            IF(JBODY==IAK) PXGEMS(JLEN,JBODY,INPP)=PXGEMS(JLEN,JBODY,INPP)+ZCOL_PRIOR !diagonal elements

            PXGEMS(JLEN,JBODY,INPP)=PXGEMS(JLEN,JBODY,INPP) + PWAK(JLEN,JBODY,IAK)*(ZCOL-ZCOL_PRIOR) 

          ENDDO
        ENDDO
      ENDIF
  
    ENDIF
  ENDDO

ENDDO ! JBODY

DEALLOCATE(ZGEMSMODEL5,ZGEMS_AK5)
DEALLOCATE(ILEVB,LLBELO,LLBELS,LLBLOW,LLBLES,ZLNPRESO)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GRG_AK_OP',1,ZHOOK_HANDLE)
END SUBROUTINE GRG_AK_OP
