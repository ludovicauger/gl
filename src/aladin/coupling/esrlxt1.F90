SUBROUTINE ESRLXT1(KGALEF,PALFA,PGM,PGT3GMV,PGT3GMVS,PGT3GFL,PGT1GMV, &
 & PGT1GMVS,PGT1GFL)   
 
!**** *ESRLXT1* - Coupling of variables at time t1 
 
!     Purpose : Add the contribution of large-scale fields 
!     -------   to obtain modified value of state 1 variable with 
!               semi-implicit correction. 
 
!** Interface : 
!   ---------- 
!              *CALL* *ESRLXT1(....) 
!              Explicit arguments : 
!              ------------------- 
!              KGALEF : number of effective alpha functions 

!              PALFA   : alpha functions 
!           PGT3GMV : 
!           PGT3GMVS: 
!           PGT3GFL : 
!           PGT1GMV : 
!           PGT1GMVS: 
!           PGT1GFL :               

!          Implicit arguments :  Dimensions, 
!          -------------------   indirect addressing array for alpha 
!     Method. 
!     ------ 
!     Externals. 
!     --------- 
!            ESEIMPLS:  semi-implicit correction on large-scale fields 
!     Reference. 
!     --------- 
!     Documentation of ARPEGE/ALADIN 
!     Author. 
!     ------ 
!        G. Radnoti CNRM/GMAP 
!          /Entirely following the structure in ESRLX by A.J./ 
!     Modifications. 
!     ------------- 
!        Original : 14/01/1994 
!        09/02/95 : R. Bubnova: new variables 
!        Modified : 95-06-03  F90-LD 
!        Modified : 96-06-12  L.D. ->AL06 
!        C. Fischer 00-07-06  change cdonf4/='N' into /='S' (pred/corr) 
!        Modified : 01-03-15 M. Szczech  thermodynamical ozone 
!        13-10-2002, J. Masek: PC bugfix. 
!        A. Bogatchev : 03-05-01 B-level - add npsp in tests 
!        C. Moussy    : New GMV, GMVS, GFL structure
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Y. Seity     : 26-Sept-2006 OMP from NEC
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
USE YOMDYNA  , ONLY : NVDVAR   ,LGWADV
 
USE YOMGMV   , ONLY : YT0

!---------------------------------------------------------------------- 
 
IMPLICIT NONE 

INTEGER(KIND=JPIM),INTENT(IN)    :: KGALEF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALFA(NEDLST,KGALEF) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NEDLST)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGT3GMV(NEDLST,NFLEVG,YT0%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGT3GMVS(NEDLST,YT0%NDIMS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGT3GFL(NEDLST,NFLEVG,NDIMCPL) 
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
 & IALFU, IALPD, IALVD, IALNHX, JFLD, JLEV     
 
REAL(KIND=JPRB) :: ZDT 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!---------------------------------------------------------------------- 

#include "eseimpls.intfb.h"

!---------------------------------------------------------------------- 
IF (LHOOK) CALL DR_HOOK('ESRLXT1',0,ZHOOK_HANDLE)
!---------------------------------------------------------------------- 
 
!*     MISCELANEOUS INITIALIZATION 
 
!     POINTERS IN ALPHA FUNCTIONS ARRAYS 
 
IALFU = MIN(NFALFA(1),KGALEF) 
IALFT = MIN(NFALFA(2),KGALEF) 
IALFQ = MIN(NFALFA(3),KGALEF) 
IALFP = MIN(NFALFA(4),KGALEF) 
IF (LNHDYN) THEN 
  IALPD = MIN(NFALFA(5),KGALEF) 
  IALVD = MIN(NFALFA(6),KGALEF) 
  IF(NVDVAR == 4 .AND. .NOT.LGWADV) THEN
    IALNHX = MIN(NFALFA(7),KGALEF) 
  ENDIF 
ENDIF 

!* 
!-------------------------------------------------------------------- 
 
IF(NCONF/100 /= 7.AND.(NCURRENT_ITER == 0.OR.LPC_FULL)) THEN 
!     No semi implicit corection in case of CANARI and ITERATIVE step 
 
!     1. SEMI IMPLICIT CORRECTION ON LARGE SCALE FIELDS 
 
  ZDT=TDT 
 
  CALL ESEIMPLS(NEDLST,1,NEDLST,ZDT,PGM, &
   & PGT3GMV(1,1,YT0%MSPD),PGT3GMV(1,1,YT0%MSVD), &
   & PGT3GMV(1,1,YT0%MTL),PGT3GMV(1,1,YT0%MSPDL),PGT3GMVS(1,YT0%MSPL), &
   & PGT3GMV(1,1,YT0%MDIV),PGT3GMV(1,1,YT0%MTM), &
   & PGT3GMV(1,1,YT0%MSPDM),PGT3GMVS(1,YT0%MSPM), &
   & ZUSIC,ZVSIC,ZTSIC,ZPDSIC,ZVDSIC,ZSPSIC)   
   
!$OMP parallel
!$OMP workshare
 
  PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MU)=PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MU) &
   & +ZUSIC(1:NEDLST,1:NFLEVG)   
 
  PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MV)=PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MV) &
   & +ZVSIC(1:NEDLST,1:NFLEVG)   
 
  PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MT)=PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MT) &
   & +ZTSIC(1:NEDLST,1:NFLEVG)   
!$OMP end workshare nowait
 
  IF (LNHDYN) THEN 
!$OMP workshare
    PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MSPD)= &
     & PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MSPD) &
     & +ZPDSIC(1:NEDLST,1:NFLEVG)   
 
    PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MSVD)= &
     & PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MSVD) &
     & +ZVDSIC(1:NEDLST,1:NFLEVG)   
!$OMP end workshare nowait
 
  ENDIF 
  
!$OMP workshare
  PGT3GMVS(1:NEDLST,YT0%MSP)= &
   & PGT3GMVS(1:NEDLST,YT0%MSP) &
   & +ZSPSIC(1:NEDLST)   
!$OMP end workshare
!$OMP end parallel

ENDIF 
 
!-------------------------------------------------------------------- 
!     2.  COUPLING 
! about GT1GMV
!$OMP parallel
!$OMP do
DO JLEV=1,NFLEVG 
! U-component 
  PGT1GMV(1:NEDLST,JLEV,YT0%MU)= &
   & (1.0_JPRB-PALFA(1:NEDLST,IALFU))*&
   & PGT1GMV(1:NEDLST,JLEV,YT0%MU)+ &
   & PALFA(1:NEDLST,IALFU) * PGT3GMV(1:NEDLST,JLEV,YT0%MU)   

! V-component 
  PGT1GMV(1:NEDLST,JLEV,YT0%MV)= &
   & (1.0_JPRB-PALFA(1:NEDLST,IALFU))*&
   & PGT1GMV(1:NEDLST,JLEV,YT0%MV)+ &
   & PALFA(1:NEDLST,IALFU) * PGT3GMV(1:NEDLST,JLEV,YT0%MV)   
 
! Temperature 
  PGT1GMV(1:NEDLST,JLEV,YT0%MT) = &
   & (1.0_JPRB-PALFA(1:NEDLST,IALFT))* &
   & PGT1GMV(1:NEDLST,JLEV,YT0%MT) + &
   & PALFA(1:NEDLST,IALFT) * PGT3GMV(1:NEDLST,JLEV,YT0%MT)   
 
  IF (LNHDYN) THEN 
! Pressure departure      
    PGT1GMV(1:NEDLST,JLEV,YT0%MSPD)=&
     & (1.0_JPRB-PALFA(1:NEDLST,IALPD))* &
     & PGT1GMV(1:NEDLST,JLEV,YT0%MSPD)+ &
     & PALFA(1:NEDLST,IALPD) *  PGT3GMV(1:NEDLST,JLEV,YT0%MSPD)   
 
! Vertical divergence    
    PGT1GMV(1:NEDLST,JLEV,YT0%MSVD)=&
     & (1.0_JPRB-PALFA(1:NEDLST,IALVD))*&
     & PGT1GMV(1:NEDLST,JLEV,YT0%MSVD)+ &
     & PALFA(1:NEDLST,IALVD) *  PGT3GMV(1:NEDLST,JLEV,YT0%MSVD)   
          
    IF(NVDVAR == 4 .AND. .NOT.LGWADV) THEN
      PGT1GMV(1:NEDLST,JLEV,YT0%MNHX)=&
       & (1.0_JPRB-PALFA(1:NEDLST,IALNHX))*&
       & PGT1GMV(1:NEDLST,JLEV,YT0%MNHX)+ &
       & PALFA(1:NEDLST,IALNHX) *  PGT3GMV(1:NEDLST,JLEV,YT0%MNHX)   
    ENDIF
  ENDIF 
ENDDO
!$OMP end do nowait
! about GT1GMVS 
!$OMP workshare
PGT1GMVS(1:NEDLST,YT0%MSP)= &
 & (1.0_JPRB-PALFA(1:NEDLST,IALFP))* PGT1GMVS(1:NEDLST,YT0%MSP)+ &
 & PALFA(1:NEDLST,IALFP) * PGT3GMVS(1:NEDLST,YT0%MSP)   
!$OMP end workshare nowait

! about GT1GFL
!$OMP do
DO JFLD=1,NDIMCPL
  DO JLEV=1, NFLEVG    
    PGT1GFL(1:NEDLST,JLEV,JFLD)=&
     & (1.0_JPRB-PALFA(1:NEDLST,IALFQ))*&
     & PGT1GFL(1:NEDLST,JLEV,JFLD)+ &
     & PALFA(1:NEDLST,IALFQ) *PGT3GFL(1:NEDLST,JLEV,JFLD)   
     
  ENDDO
ENDDO
!$OMP end parallel

!---------------------------------------------------------------------- 
IF (LHOOK) CALL DR_HOOK('ESRLXT1',1,ZHOOK_HANDLE)
END SUBROUTINE ESRLXT1 
