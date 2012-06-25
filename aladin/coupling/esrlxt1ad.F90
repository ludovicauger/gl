SUBROUTINE ESRLXT1AD(KGALEF,PALFA,PGM,PGT3GMV,PGT3GMVS,PGT3GFL,PGT1GMV, &
 & PGT1GMVS,PGT1GFL)   
 
!**** *ESRLXT1AD* - Adjoint of the Coupling of variables at time t1

!     Purpose : Add the contribution of large-scale fields
!     -------   to obtain modified value of state 1 variable with
!               semi-implicit correction.

!** Interface :
!   ----------
!              *CALL* *ESRLXT1AD(....)
!     Method.
!     ------
!     Externals.
!     ---------
!            ESEIMPLSAD:  semi-implicit correction on large-scale fields
!     Reference.
!     ---------
!     Gustafsson et al.: "Sensitivity of forecast errors to initial and
!                         lateral boundary conditions"
!     in Tellus, vol. 50A, pp 167-185, 1998
!     Author.
!     ------
!        C. Fischer CNRM/GMAP

!     Modifications.
!     -------------
!        Original : 1998-11-19
!                   after esrlxt1 from cycle AL09
!        C. Fischer 00-07-06 change cdonf4/='N' into /='S' (pred/corr)
!        G. Radnoti 03-10-07 adaptation to GMV/GFL
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K. Yessad (Aug 2009): cleaning
!---------------------------------------------------------------------- 
 
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
 
USE YOMCT0   , ONLY : NCONF    ,LNHDYN   ,LPC_FULL 
USE YOMDYN   , ONLY : TDT      ,NCURRENT_ITER 
USE YOMDIM   , ONLY :  NFLEVG 
USE YEMBICU  , ONLY : NFALFA 
 
USE YEMGT3B  , ONLY : NEDLST 
USE YEMDYN   , ONLY : NDIMCPL
 
USE YOMGMV   , ONLY : YT0
 
!---------------------------------------------------------------------- 

IMPLICIT NONE 

INTEGER(KIND=JPIM),INTENT(IN)    :: KGALEF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALFA(NEDLST,KGALEF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NEDLST)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGT3GMV(NEDLST,NFLEVG,YT0%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGT3GMVS(NEDLST,YT0%NDIMS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGT3GFL(NEDLST,NFLEVG,NDIMCPL) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGT1GMV(NEDLST,NFLEVG,YT0%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGT1GMVS(NEDLST,YT0%NDIMS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGT1GFL(NEDLST,NFLEVG,NDIMCPL) 

!---------------------------------------------------------------------- 

REAL(KIND=JPRB) :: ZUSIC(NEDLST,NFLEVG) 
REAL(KIND=JPRB) :: ZVSIC(NEDLST,NFLEVG) 
REAL(KIND=JPRB) :: ZTSIC(NEDLST,NFLEVG) 
REAL(KIND=JPRB) :: ZPDSIC(NEDLST,NFLEVG) 
REAL(KIND=JPRB) :: ZVDSIC(NEDLST,NFLEVG) 
REAL(KIND=JPRB) :: ZSPSIC(NEDLST) 
 
INTEGER(KIND=JPIM) :: IALFP, IALFQ,  IALFT, &
 & IALFU, IALPD, IALVD, JFLD, JLEV     
 
REAL(KIND=JPRB) :: ZDT 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!---------------------------------------------------------------------- 
#include "eseimplsad.intfb.h"
!---------------------------------------------------------------------- 
IF (LHOOK) CALL DR_HOOK('ESRLXT1AD',0,ZHOOK_HANDLE)
!---------------------------------------------------------------------- 
 
!*     MISCELANEOUS INITIALIZATION 
ZUSIC(:,:) = 0.0_JPRB
ZVSIC(:,:) = 0.0_JPRB
ZTSIC(:,:) = 0.0_JPRB
ZPDSIC(:,:) = 0.0_JPRB
ZVDSIC(:,:) = 0.0_JPRB
ZSPSIC(:) = 0.0_JPRB 

!     POINTERS IN ALPHA FUNCTIONS ARRAYS 
IALFU = MIN(NFALFA(1),KGALEF) 
IALFT = MIN(NFALFA(2),KGALEF) 
IALFQ = MIN(NFALFA(3),KGALEF) 
IALFP = MIN(NFALFA(4),KGALEF) 
IF (LNHDYN) THEN 
  IALPD = MIN(NFALFA(5),KGALEF) 
  IALVD = MIN(NFALFA(6),KGALEF) 
ENDIF 

!* 
!-------------------------------------------------------------------- 
!          2. COUPLING 
DO JLEV = 1,NFLEVG 
! U-component
  PGT3GMV(1:NEDLST,JLEV,YT0%MU) =PALFA(1:NEDLST,IALFU) *  PGT1GMV(1:NEDLST,JLEV,YT0%MU)
  PGT1GMV(1:NEDLST,JLEV,YT0%MU) =(1.0_JPRB-PALFA(1:NEDLST,IALFU))* PGT1GMV(1:NEDLST,JLEV,YT0%MU) 
! V-component
  PGT3GMV(1:NEDLST,JLEV,YT0%MV) =PALFA(1:NEDLST,IALFU) *  PGT1GMV(1:NEDLST,JLEV,YT0%MV)
  PGT1GMV(1:NEDLST,JLEV,YT0%MV) =(1.0_JPRB-PALFA(1:NEDLST,IALFU))* PGT1GMV(1:NEDLST,JLEV,YT0%MV)
! Temperature
  PGT3GMV(1:NEDLST,JLEV,YT0%MT) =PALFA(1:NEDLST,IALFT) *  PGT1GMV(1:NEDLST,JLEV,YT0%MT)
  PGT1GMV(1:NEDLST,JLEV,YT0%MT) =(1.0_JPRB-PALFA(1:NEDLST,IALFT))* PGT1GMV(1:NEDLST,JLEV,YT0%MT)
  IF (LNHDYN) THEN
! Pressure departure
    PGT3GMV(1:NEDLST,JLEV,YT0%MSPD) =PALFA(1:NEDLST,IALPD) *  PGT1GMV(1:NEDLST,JLEV,YT0%MSPD)
    PGT1GMV(1:NEDLST,JLEV,YT0%MSPD) =(1.0_JPRB-PALFA(1:NEDLST,IALPD))* PGT1GMV(1:NEDLST,JLEV,YT0%MSPD)
! Vertical divergence
    PGT3GMV(1:NEDLST,JLEV,YT0%MSVD) =PALFA(1:NEDLST,IALVD) *  PGT1GMV(1:NEDLST,JLEV,YT0%MSVD)
    PGT1GMV(1:NEDLST,JLEV,YT0%MSVD) =(1.0_JPRB-PALFA(1:NEDLST,IALVD))* PGT1GMV(1:NEDLST,JLEV,YT0%MSVD)
  ENDIF
ENDDO
! Surface pressure
PGT3GMVS(1:NEDLST,YT0%MSP) =PALFA(1:NEDLST,IALFP) *  PGT1GMVS(1:NEDLST,YT0%MSP)
PGT1GMVS(1:NEDLST,YT0%MSP) =(1.0_JPRB-PALFA(1:NEDLST,IALFP))* PGT1GMVS(1:NEDLST,YT0%MSP)
DO JFLD=1,NDIMCPL
  DO JLEV=1, NFLEVG
    PGT3GFL(1:NEDLST,JLEV,JFLD) =PALFA(1:NEDLST,IALFQ) *  PGT1GFL(1:NEDLST,JLEV,JFLD)
    PGT1GFL(1:NEDLST,JLEV,JFLD) =(1.0_JPRB-PALFA(1:NEDLST,IALFQ))* PGT1GFL(1:NEDLST,JLEV,JFLD)
  ENDDO
ENDDO

!--------------------------------------------------------------------
!     1. SEMI IMPLICIT CORRECTION ON LARGE SCALE FIELDS
IF(NCONF/100 /= 7.AND.(NCURRENT_ITER == 0.OR.LPC_FULL)) THEN 
!     No semi implicit corection in case of CANARI and ITERATIVE step 
  ZDT=TDT
  ZUSIC(1:NEDLST,1:NFLEVG) = PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MU) 
  ZVSIC(1:NEDLST,1:NFLEVG) = PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MV)
  ZTSIC(1:NEDLST,1:NFLEVG) = PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MT)
  IF(LNHDYN) THEN
    ZPDSIC(1:NEDLST,1:NFLEVG) = PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MSPD) 
    ZVDSIC(1:NEDLST,1:NFLEVG) = PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MSVD)
  ENDIF
  ZSPSIC(1:NEDLST) = PGT3GMVS(1:NEDLST,YT0%MSP) 
!     1. SEMI IMPLICIT CORRECTION ON LARGE SCALE FIELDS 
 
  CALL ESEIMPLSAD(NEDLST,1,NEDLST,ZDT,PGM, &
   & PGT3GMV(1,1,YT0%MSPD),PGT3GMV(1,1,YT0%MSVD), &
   & PGT3GMV(1,1,YT0%MTL),PGT3GMV(1,1,YT0%MSPDL),PGT3GMVS(1,YT0%MSPL), &
   & PGT3GMV(1,1,YT0%MDIV),PGT3GMV(1,1,YT0%MTM), &
   & PGT3GMV(1,1,YT0%MSPDM),PGT3GMVS(1,YT0%MSPM), &
   & ZUSIC,ZVSIC,ZTSIC,ZPDSIC,ZVDSIC,ZSPSIC)   
ENDIF 

!---------------------------------------------------------------------- 
IF (LHOOK) CALL DR_HOOK('ESRLXT1AD',1,ZHOOK_HANDLE)
END SUBROUTINE ESRLXT1AD 
