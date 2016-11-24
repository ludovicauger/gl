SUBROUTINE MOPITT_PROFILE_AK_OP(KFLEVG,KPPM,KDLEN,KLEN,KDCOUNT,KGRIBC,KCOUNT,&
 & KAK,PWAK,PAPAK,PRESO,PRESH5,PRESF5,PXP5,PXPD5,YDGP5,&
 & KDPP,PXGEMS)  

!**** MOPITT_PROFILE_AK_OP - Observation operator for MOPITT V4

!     A. Dethof              ECMWF           22-Feb-06

!     PURPOSE
!     -------

!        FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBSERVED.
!        Based on MOPITT Version 4 Product User's Guide

!**   INTERFACE
!     ---------

!        CALL MOPITT_PROFILE_AK_OP(KDLEN,KLEN,KDCOUNT,KGRIBC,KCOUNT,
!    I                  KAK,PWAK,PRESO,PRESH5,PRESF5,PXP5,PXPD5,YDGP5,
!    O                  KDPP,PXGEMS)
!     WHERE KDLEN   : FIRST DIMENSION (Observations)            (INPUT)
!           KLEN    : ACTUAL NUMBER OF OBSERVATIONS             (INPUT)
!           KDCOUNT : SECOND DIMENSION (Data/bodies per observation),
!                     =1 for total columns, > 1 for partial columns (INPUT)
!           KGRIBC  : PARAMETER FOR POST-PROCESSING             (INPUT)
!           KCOUNT  : COUNTER FOR THE PARTICULAR OBS. PARAMETER (INPUT)
!           KAK     : Number of averaging kernel elements       (INPUT)
!           PWAK    : Weights for averaging kernels             (INPUT)
!           PAPAK   : Apriori values for averaging kernels      (INPUT)
!           PRESO   : Output PRESSURES (ak pressures)           (INPUT)
!           PRESH5  : HALF LEVEL PRESSURES                      (INPUT)
!           PRESF5  : FULL LEVEL PRESSURES                      (INPUT)
!           PXP5    : INTERMEDIATE ARRAY                        (INPUT)
!           PXPD5   : ..................                        (INPUT)
!           YDGP5   : CHEM AT MODEL FULL LEVELS                 (INPUT)
!           KDPP    : Number of fields, dimension of PXPP
!           PXGEMS   : CHEM layer value                         (OUTPUT)

!        MOPITT_PROFILE_AK_OP IS CALLED FROM HOP

!**   METHOD
!     ------

!        Calculate model CO partial column observation operator for each layer  as:
!        col_mod = col_ap + wak*(x_mod-x_ap), where
!        wak= averaging kernel vector (transpose)
!        x_mod, x_ap= model and apriori log(VMR) profiles (vmr has to be in ppb) on ak levels
!        col_ap = ZK*zdp*VMR(x_ap): apriori partial column
!        ZK = 2.12E13(mol/cm2)/(hPa ppb) = 9.858e-11(kg/m2)/(Pa ppb)
!        Retrieval pressure grid is 100, 200, 300, 400, 500 ,600, 700, 800, 900, psurf
!        Fewer levels if psurf<900 hPa.

!**   EXTERNALS
!     ---------

!        PPFLEV  - FIND PRESSURE LEVEL UNDER SPECIFIED PRESSURES
!        PPQ     - PERFORM VERTICAL INTERPOLATION OF CO FIELD TO
!                  AVERAGING KERNEL LEVELS

!**   AUTHOR  
!     ------
!     A.Dethof    18-Nov-2009: Copy of grg_ak_op.F90 to use with  
!                              MOPITT V4 data

!**   MODIFICATIONS
!     -------------
!     A.Inness    21-Jan-2013: Add CHEM fields
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE PARCMA   , ONLY : JPMX_AK
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RG, RMD, RMCO
USE YOMLUN   , ONLY : NULOUT
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH

IMPLICIT NONE

INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KFLEVG
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KPPM
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KDCOUNT
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KGRIBC
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KCOUNT(KDLEN) 
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KAK(KDLEN,KDCOUNT)  
REAL(KIND=JPRB)     ,INTENT(IN)    :: PWAK(KDLEN,KDCOUNT,JPMX_AK) 
REAL(KIND=JPRB)     ,INTENT(IN)    :: PAPAK(KDLEN,KDCOUNT,JPMX_AK)
REAL(KIND=JPRB)     ,INTENT(IN)    :: PRESO(KDLEN,KDCOUNT,JPMX_AK) 
REAL(KIND=JPRB)     ,INTENT(IN)    :: PRESH5(KDLEN,0:KFLEVG) 
REAL(KIND=JPRB)     ,INTENT(IN)    :: PRESF5(KDLEN,KFLEVG) 
REAL(KIND=JPRB)     ,INTENT(IN)    :: PXP5(KDLEN,0:KFLEVG,KPPM) 
REAL(KIND=JPRB)     ,INTENT(IN)    :: PXPD5(KDLEN,0:KFLEVG,KPPM) 
TYPE (TYPE_GOM_PLUS),INTENT(IN)    :: YDGP5
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KDPP
REAL(KIND=JPRB)     ,INTENT(OUT)   :: PXGEMS(KDLEN,KDCOUNT,KDPP) 

INTEGER(KIND=JPIM), ALLOCATABLE :: ILEVB(:,:,:)
LOGICAL, ALLOCATABLE :: LLBELO(:,:),LLBLOW(:),LLBELS(:,:),LLBLES(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZLNPRESO(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGEMSMODEL5(:,:),ZGEMS_AK5(:,:)
REAL(KIND=JPRB)  :: ZPRESO(KDLEN,JPMX_AK)
REAL(KIND=JPRB)  :: ZAPAK(KDLEN,JPMX_AK)

INTEGER(KIND=JPIM) :: JGEMS,JLEN,JCHEM
INTEGER(KIND=JPIM) :: ILEN,IMXCNT,IMXKAK,INPP,IAK
INTEGER(KIND=JPIM) :: JLEVP,JBODY
REAL(KIND=JPRB) :: ZRGI, ZDP,ZVMR2MMR,ZCOL,ZCOL_PRIOR,ZDPJ,ZCOL_PRIORJ
REAL(KIND=JPRB) :: ZSCALE_AK
REAL(KIND=JPRB) :: ZMMR2VMRCO,ZK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!#include "abor1.intfb.h"
#include "ppflev.intfb.h"
!#include "ppq.intfb.h"
#include "pppwc.intfb.h"
!     ------------------------------------------------------------------
!*    1.  PREPARATION
!*    1.1 MAX. NO. OF LEVELS/obs

IF (LHOOK) CALL DR_HOOK('MOPITT_PROFILE_AK_OP',0,ZHOOK_HANDLE)

ZRGI=1.0_JPRB/RG
ZMMR2VMRCO=RMD/RMCO!*1.e9
ZK=9.858e-11
ZVMR2MMR=1._JPRB
ZVMR2MMR=RMCO/RMD

ILEN   = KLEN
IMXCNT = MAXVAL(KCOUNT(1:ILEN))
IF(IMXCNT > 1) THEN
  WRITE(NULOUT,*) 'MOPITT_PROFILE_AK_OP: Assimilating MOPITT CO profiles'
ENDIF

IMXKAK=MAXVAL(KAK(1:ILEN,1:IMXCNT))

!INPP=0
INPP=1

!*    1.2 Calculate model partial columns for obs operator
PXGEMS(:,:,:)=0.0_JPRB

ALLOCATE(ILEVB(KDLEN,IMXKAK,KPPM))
ALLOCATE(LLBELO(KDLEN,IMXKAK))
ALLOCATE(LLBELS(KDLEN,IMXKAK))
ALLOCATE(LLBLOW(IMXKAK))
ALLOCATE(LLBLES(IMXKAK))
ALLOCATE(ZLNPRESO(KDLEN,IMXKAK))
ALLOCATE(ZGEMSMODEL5(KDLEN,KFLEVG))
ALLOCATE(ZGEMS_AK5(KDLEN,IMXKAK))

DO JBODY=1,IMXCNT

!*    1.2 FIND OUT MODEL PRESSURE LEVEL BELOW SPECIFIED (averaging kernel) PRESSURES
  ZPRESO(:,:)=0.0_JPRB
  ZLNPRESO(:,:)=0.0_JPRB
  ZPRESO(1:ILEN,1:IMXKAK)=PRESO(1:ILEN,JBODY,1:IMXKAK)

  CALL PPFLEV(KDLEN,1,ILEN,KFLEVG,IMXKAK,KPPM,ZPRESO,PRESH5,PRESF5,ILEVB,&
   & LLBELO,LLBELS,LLBLOW,LLBLES)  

  DO JLEVP=1,IMXKAK
    ZLNPRESO(1:ILEN,JLEVP) = LOG(ZPRESO(1:ILEN,JLEVP))
  ENDDO

!*    2. Convert model CO values to VMR, interpolate model CO profile to 
!        averaging kernel pressure levels and calculate model total column 
!        CO field using MOPITT AKs

  DO JLEN=1,ILEN     ! loop over observations  (header entries)
    DO IAK=1,IMXKAK
     ZAPAK(JLEN,IAK)=PAPAK(JLEN,1,IAK)!*ZMMR2VMRCO
     if (iak == jbody) then
       IF (IAK == 1) THEN
         ZDPJ=0.5*ZPRESO(JLEN,IAK) 
       ELSE
         ZDPJ=ZPRESO(JLEN,IAK)-ZPRESO(JLEN,IAK-1)
       ENDIF
       ZCOL_PRIORJ = PAPAK(JLEN,JBODY,IAK)
     endif
    ENDDO
  ENDDO

  DO JGEMS=1,YDGP5%NGEMS
    IF(YDGP5%GEMS_IGRIB(JGEMS)==KGRIBC) THEN
!      IF(INPP+1 > KDPP) CALL ABOR1('MOPITT_PROFILE_AK_OP: KDPP EXCEEDED, CHEM')
!      INPP=INPP+1
      DO JLEN=1,ILEN
        ZGEMSMODEL5(JLEN,1:KFLEVG)= &
         & YDGP5%GEMS(JLEN,1:KFLEVG,IH,JGEMS)!*ZMMR2VMRCO           
        DO JLEVP=2,KFLEVG
          IF(ZGEMSMODEL5(JLEN,JLEVP) <= 0._JPRB) THEN
             ZGEMSMODEL5(JLEN,JLEVP) =ZGEMSMODEL5(JLEN,JLEVP-1)
          ENDIF
        ENDDO
      ENDDO

!      WHERE(ZGEMSMODEL5(1:ILEN,0:KFLEVG) <= 0.1_JPRB) ZGEMSMODEL5 = 0.1_JPRB

!*    2.1 Model CO VMR profile interpolated to AK pressures
!         (this works only for total column CO data at the moment (ICOUNT=1).
!         If there are partial columns with averaging kernels ppq will 
!         have to be called several times or rewritten)

!      CALL PPQ(KDLEN,1,ILEN,KFLEVG,IMXKAK,1,KPPM,ILEVB, ZPRESO,LLBELO,LLBLOW,&
!       & PXP5,PXPD5,ZGEMSMODEL5, ZGEMS_AK5)
      CALL PPPWC(KDLEN,1,ILEN,KFLEVG,IMXKAK,1,KPPM,ILEVB,&
       & ZPRESO,ZLNPRESO,LLBELS,LLBLES,&
       & PXP5,PXPD5,ZGEMSMODEL5,&
       & ZGEMS_AK5)

!        DO JLEN=1,ILEN     ! loop over observations  (header entries)
!          DO IAK=1,IMXKAK
!            ZDP=0._JPRB
!            ! Layers for MOPITT V5
!            IF(IAK == 1) THEN
!              ZDP=7400._JPRB                            ! topmost layer =74hPa
!            ELSE
!              ZDP=ZPRESO(JLEN,IAK)-ZPRESO(JLEN,IAK-1)  ! other layers
!            ENDIF
!
!
!          IF(IAK <= KAK(JLEN,1)) THEN
!              IF(ZGEMS_AK5(jlen,IAK) <= 0._JPRB) &
!               & CALL ABOR1('MOPITT_PROFILE_AK_OP: ZGEMS_AK5 <= 0. Can not calculate LOG10. ABORT!')
!            PXGEMS(JLEN,1,INPP)=PXGEMS(JLEN,1,INPP) + &
!             &  ZK*ZAPAK(JLEN,IAK)*ZDP + &
!             &  PWAK(JLEN,1,IAK)*(LOG10(ZGEMS_AK5(jlen,IAK))-LOG10(ZAPAK(JLEN,IAK)))
!          ENDIF
!        ENDDO
!
!      ENDDO

        DO IAK=1,IMXKAK  
          DO JLEN=1,ILEN     ! loop over observations  (header entries)
            IF (IAK == 1) THEN
              ZDP=0.5*ZPRESO(JLEN,IAK) 
              ZCOL=ZGEMS_AK5(JLEN,IAK) 
            ELSE
              ZDP=ZPRESO(JLEN,IAK)-ZPRESO(JLEN,IAK-1)
              ZCOL=ZGEMS_AK5(JLEN,IAK)-ZGEMS_AK5(JLEN,IAK-1)
            ENDIF
            ZCOL_PRIOR=PAPAK(JLEN,JBODY,IAK)*ZVMR2MMR*(ZDP*ZRGI)
            IF(JBODY==IAK) PXGEMS(JLEN,JBODY,INPP)=PXGEMS(JLEN,JBODY,INPP)+ZCOL_PRIOR !diagonal elements

            ZSCALE_AK=0._JPRB
            IF (ZDP > 0._JPRB .AND. PAPAK(JLEN,JBODY,IAK) /= 0._JPRB) &
              &  ZSCALE_AK=(ZDPJ/ZDP)*(ZCOL_PRIORJ/PAPAK(JLEN,JBODY,IAK))
            IF (ZSCALE_AK < 10._JPRB) &
              &  PXGEMS(JLEN,JBODY,INPP)=PXGEMS(JLEN,JBODY,INPP) + ZSCALE_AK*PWAK(JLEN,JBODY,IAK)*(ZCOL-ZCOL_PRIOR) 

          ENDDO
        ENDDO
    ENDIF
  ENDDO

ENDDO ! JBODY

DEALLOCATE(ZGEMSMODEL5,ZGEMS_AK5)
DEALLOCATE(ILEVB,LLBELO,LLBELS,LLBLOW,LLBLES,ZLNPRESO)

IF (LHOOK) CALL DR_HOOK('MOPITT_PROFILE_AK_OP',1,ZHOOK_HANDLE)

END SUBROUTINE MOPITT_PROFILE_AK_OP
