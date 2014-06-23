SUBROUTINE MOPITT_AK_OP(KDLEN,KLEN,KDCOUNT,CDPAR,KCOUNT,&
 & KAK,PWAK,PAPAK,PRESO,PRESH5,PRESF5,PXP5,PXPD5,YDGEMSPROF5,&
 & KDPP,PXGEMS)  

!**** MOPITT_AK_OP - Observation operator for MOPITT V4

!     A. Dethof              ECMWF           22-Feb-06

!     PURPOSE
!     -------

!        FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBSERVED.
!        Based on MOPITT Version 4 Product User's Guide

!**   INTERFACE
!     ---------

!        CALL MOPITT_AK_OP(KDLEN,KLEN,KDCOUNT,CDPAR,KCOUNT,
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
!           PRESO   : Output PRESSURES (ak pressures)           (INPUT)
!           PRESH5  : HALF LEVEL PRESSURES                      (INPUT)
!           PRESF5  : FULL LEVEL PRESSURES                      (INPUT)
!           PXP5    : INTERMEDIATE ARRAY                        (INPUT)
!           PXPD5   : ..................                        (INPUT)
!           YDGEMSPROF5: GRG AT MODEL FULL LEVELS                (INPUT)
!           KDPP    : Number of fields, dimension of PXPP
!           PXGEMS   : GRG layer value                           (OUTPUT)

!        MOPITT_AK_OP IS CALLED FROM HOP

!**   METHOD
!     ------

!        Calculate model total CO column (Col)  as:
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
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMCST   , ONLY : RG, RMD, RMCO
USE YOMLUN   , ONLY : NULERR
USE YOM_YGFL , ONLY : YGFL
USE TYPE_GEMS_PROFILES, ONLY : TYPE_GEMSPROF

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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESH5(KDLEN,0:YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5(KDLEN,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXP5(KDLEN,0:YRDIMV%NFLEVG,YRDIMF%NPPM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXPD5(KDLEN,0:YRDIMV%NFLEVG,YRDIMF%NPPM) 
TYPE (TYPE_GEMSPROF),INTENT(IN)  :: YDGEMSPROF5(KDLEN,YGFL%NGEMS)
INTEGER(KIND=JPIM),INTENT(IN)    :: KDPP
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXGEMS(KDLEN,KDCOUNT,KDPP) 

INTEGER(KIND=JPIM), ALLOCATABLE :: ILEVB(:,:,:)
LOGICAL, ALLOCATABLE :: LLBELO(:,:),LLBLOW(:),LLBELS(:,:),LLBLES(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGEMSMODEL5(:,:),ZGEMS_AK5(:,:)
REAL(KIND=JPRB)  :: ZPRESO(KDLEN,JPMX_AK)
REAL(KIND=JPRB)  :: ZAPAK(KDLEN,JPMX_AK)

INTEGER(KIND=JPIM) :: JGEMS,JGRG,JLEN,JCHEM,IGRIB
INTEGER(KIND=JPIM) :: ILEN,IMXCNT,IMXKAK,INPP,IAK
INTEGER(KIND=JPIM) :: JLEVP
LOGICAL :: LLFIELD
REAL(KIND=JPRB) :: ZRGI, ZDP,ZMMR2VMRCO,ZK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "ppflev.intfb.h"
#include "ppq.intfb.h"
!     ------------------------------------------------------------------
!*    1.  PREPARATION
!*    1.1 MAX. NO. OF LEVELS/obs

ASSOCIATE(NCHEM=>YGFL%NCHEM, YGRG=>YGFL%YGRG, NGRG=>YGFL%NGRG, &
 & YCHEM=>YGFL%YCHEM, NGEMS=>YGFL%NGEMS)
IF (LHOOK) CALL DR_HOOK('MOPITT_AK_OP',0,ZHOOK_HANDLE)

ZRGI=1.0_JPRB/RG
ZMMR2VMRCO=RMD/RMCO*1.e9
ZK=9.858e-11

ILEN   = KLEN
IMXCNT = MAXVAL(KCOUNT(1:ILEN))
IF(IMXCNT > 1) THEN
  WRITE(NULERR,*) 'MOPITT_AK_OP: ROUTINE DOES NOT WORK FOR IMXCNT>1. IMXCNT=',IMXCNT
  CALL ABOR1('MOPITT_AK_OP: ROUTINE DOES NOT WORK FOR IMXCNT>1.')
ENDIF

ZPRESO(:,:)=PRESO(:,1,:)
IMXKAK=MAXVAL(KAK(1:ILEN,1:IMXCNT))

IGRIB=-1
LLFIELD=.false.
GRG_LOOP: DO JGRG=1,NGRG
  LLFIELD=CDPAR == TRIM(YGRG(JGRG)%CNAME)
  IF(LLFIELD) THEN
    IGRIB=YGRG(JGRG)%IGRBCODE
    EXIT GRG_LOOP
  ENDIF
ENDDO GRG_LOOP

CHEM_LOOP: DO JCHEM=1,NCHEM
  LLFIELD=(CDPAR == TRIM(YCHEM(JCHEM)%CNAME)).AND.YCHEM(JCHEM)%LASSIM
  IF(LLFIELD) THEN
    IGRIB=YCHEM(JCHEM)%IGRBCODE
    EXIT CHEM_LOOP
  ENDIF
ENDDO CHEM_LOOP

INPP=0

ALLOCATE(ILEVB(KDLEN,IMXKAK,YRDIMF%NPPM))
ALLOCATE(LLBELO(KDLEN,IMXKAK))
ALLOCATE(LLBELS(KDLEN,IMXKAK))
ALLOCATE(LLBLOW(IMXKAK))
ALLOCATE(LLBLES(IMXKAK))

!*    1.2 FIND OUT MODEL PRESSURE LEVEL BELOW SPECIFIED (averaging kernel) PRESSURES


CALL PPFLEV(KDLEN,1,ILEN,YRDIMV%NFLEVG,IMXKAK,YRDIMF%NPPM,ZPRESO,PRESH5,PRESF5,ILEVB,&
 & LLBELO,LLBELS,LLBLOW,LLBLES)  

!*    2. Convert model CO values to VMR, interpolate model CO profile to 
!        averaging kernel pressure levels and calculate model total column 
!        CO field using MOPITT AKs

DO JLEN=1,ILEN     ! loop over observations  (header entries)
  DO IAK=1,IMXKAK
   ZAPAK(JLEN,IAK)=PAPAK(JLEN,1,IAK)*ZMMR2VMRCO
  ENDDO
ENDDO

DO JGEMS=1,NGEMS
  IF(YDGEMSPROF5(1,JGEMS)%IGRIB==IGRIB) THEN
    IF(INPP+1 > KDPP) CALL ABOR1('MOPITT_AK_OP: KDPP EXCEEDED, GRG')
    INPP=INPP+1
    ALLOCATE(ZGEMSMODEL5(KDLEN,0:YRDIMV%NFLEVG))
    ALLOCATE(ZGEMS_AK5(KDLEN,IMXKAK))
    DO JLEN=1,ILEN
      ZGEMSMODEL5(JLEN,1:YRDIMV%NFLEVG)= &
       & YDGEMSPROF5(JLEN,JGEMS)%MODELPROF(1:YRDIMV%NFLEVG)*ZMMR2VMRCO           
      ZGEMSMODEL5(JLEN,0)= &
       & MAX(0.1_JPRB,YDGEMSPROF5(JLEN,JGEMS)%MODELPROF(1)*ZMMR2VMRCO)
      DO JLEVP=1,YRDIMV%NFLEVG
        IF(ZGEMSMODEL5(JLEN,JLEVP) <= 0._JPRB) THEN
           ZGEMSMODEL5(JLEN,JLEVP) =ZGEMSMODEL5(JLEN,JLEVP-1)
        ENDIF
      ENDDO
    ENDDO

    WHERE(ZGEMSMODEL5(1:ILEN,0:YRDIMV%NFLEVG) <= 0.1_JPRB) ZGEMSMODEL5 = 0.1_JPRB

!*    2.1 Model CO VMR profile interpolated to AK pressures
!         (this works only for total column CO data at the moment (ICOUNT=1).
!         If there are partial columns with averaging kernels ppq will 
!         have to be called several times or rewritten)

    CALL PPQ(KDLEN,1,ILEN,YRDIMV%NFLEVG,IMXKAK,1,YRDIMF%NPPM,ILEVB, ZPRESO,LLBELO,LLBLOW,&
     & PXP5,PXPD5,ZGEMSMODEL5, ZGEMS_AK5)

    PXGEMS(:,:,:)=0.0_JPRB

      DO JLEN=1,ILEN     ! loop over observations  (header entries)
        DO IAK=1,IMXKAK
          ZDP=0._JPRB
          ! Layers for MOPITT V5
          IF(IAK == 1) THEN
            ZDP=7400._JPRB                            ! topmost layer =74hPa
          ELSE
            ZDP=ZPRESO(JLEN,IAK)-ZPRESO(JLEN,IAK-1)  ! other layers
          ENDIF


        IF(IAK <= KAK(JLEN,1)) THEN
            IF(ZGEMS_AK5(jlen,IAK) <= 0._JPRB) &
             & CALL ABOR1('MOPITT_AK_OP: ZGEMS_AK5 <= 0. Can not calculate LOG10. ABORT!')
          PXGEMS(JLEN,1,INPP)=PXGEMS(JLEN,1,INPP) + &
           &  ZK*ZAPAK(JLEN,IAK)*ZDP + &
           &  PWAK(JLEN,1,IAK)*(LOG10(ZGEMS_AK5(jlen,IAK))-LOG10(ZAPAK(JLEN,IAK)))
        ENDIF
      ENDDO

    ENDDO
    DEALLOCATE(ZGEMSMODEL5,ZGEMS_AK5)
  ENDIF
ENDDO

DEALLOCATE(ILEVB,LLBELO,LLBELS,LLBLOW,LLBLES)

IF (LHOOK) CALL DR_HOOK('MOPITT_AK_OP',1,ZHOOK_HANDLE)

END ASSOCIATE
END SUBROUTINE MOPITT_AK_OP
