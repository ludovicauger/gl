SUBROUTINE ESRLXT1(KGALEF,PALFA,PGM,PGT3GMV,PGT3GMVS,PGT3GFL,PGT1GMV,& 
  &   PGT1GMVS,PGT1GFL) 
 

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
! 
!              PALFA   : alpha functions 
!	       PGT3GMV : 
!	       PGT3GMVS: 
!	       PGT3GFL : 
!	       PGT1GMV : 
!	       PGT1GMVS: 
!	       PGT1GFL :	  		 
! 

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
!---------------------------------------------------------------------- 
 
#include "tsmbkind.h" 
 
USE YOMCT0   , ONLY : NCONF    ,LNHDYN   ,LPC_FULL 
USE YOMDYN   , ONLY : TDT      ,NCURRENT_ITER 
USE YOMDIM   , ONLY :  NFLEVG 
USE YEMBICU  , ONLY : NFALFA 
 
USE YEMGT3B  , ONLY : NEDLST 
USE YEMDYN   , ONLY : NDIMCPL
 
USE YOMLUN   , ONLY : NULOUT 

USE YOMGMV   , ONLY : YT0
 
IMPLICIT NONE 
 
 
!     DUMMY INTEGER SCALARS 

INTEGER_M :: KGALEF  
 
REAL_B :: PALFA (NEDLST,KGALEF) 
REAL_B :: PGM(NEDLST) 
 
REAL_B ::  PGT3GMV(NEDLST,NFLEVG,YT0%NDIM) 
REAL_B ::  PGT3GMVS(NEDLST,YT0%NDIMS) 
REAL_B ::  PGT3GFL(NEDLST,NFLEVG,NDIMCPL) 
 
REAL_B ::  PGT1GMV(NEDLST,NFLEVG,YT0%NDIM) 
REAL_B ::  PGT1GMVS(NEDLST,YT0%NDIMS) 
REAL_B ::  PGT1GFL(NEDLST,NFLEVG,NDIMCPL) 
 
REAL_B :: ZUSIC(NEDLST,NFLEVG) 
REAL_B :: ZVSIC(NEDLST,NFLEVG) 
REAL_B :: ZTSIC(NEDLST,NFLEVG) 
REAL_B :: ZPDSIC(NEDLST,NFLEVG) 
REAL_B :: ZVDSIC(NEDLST,NFLEVG) 
REAL_B :: ZSPSIC(NEDLST) 
 
 
!     LOCAL INTEGER SCALARS 
INTEGER_M :: IALFP, IALFQ,  IALFT,& 
             &IALFU, IALPD, IALVD, JFLD, JLEV   
 
!     LOCAL REAL SCALARS 
REAL_B :: ZDT 
 
 
!*     MISCELANEOUS INITIALIZATION 
 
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
 
IF(NCONF/100 /= 7.AND.(NCURRENT_ITER.EQ.0.OR.LPC_FULL)) THEN 
!     No semi implicit corection in case of CANARI and ITERATIVE step 
 
!     1. SEMI IMPLICIT CORRECTION ON LARGE SCALE FIELDS 
 
  ZDT=TDT 
 
   CALL ESEIMPLS(NEDLST,1,NEDLST,ZDT,PGM,PGT3GMV(1,1,YT0%MU),& 
   &PGT3GMV(1,1,YT0%MV),PGT3GMV(1,1,YT0%MT),PGT3GMV(1,1,YT0%MSPD),& 
   &PGT3GMV(1,1,YT0%MSVD),PGT3GMV(1,1,YT0%MUL),PGT3GMV(1,1,YT0%MVL),& 
   &PGT3GMV(1,1,YT0%MTL),PGT3GMV(1,1,YT0%MSPDL),PGT3GMVS(1,YT0%MSPL),& 
   &PGT3GMV(1,1,YT0%MDIV),PGT3GMV(1,1,YT0%MTM),& 
   &PGT3GMV(1,1,YT0%MSPDM),PGT3GMVS(1,YT0%MSPM),& 
   &ZUSIC,ZVSIC,ZTSIC,ZPDSIC,ZVDSIC,ZSPSIC) 
 
 
   PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MU)=PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MU)& 
   &+ZUSIC(1:NEDLST,1:NFLEVG) 
 
   PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MV)=PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MV)& 
   &+ZVSIC(1:NEDLST,1:NFLEVG) 
 
   PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MT)=PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MT)& 
   &+ZTSIC(1:NEDLST,1:NFLEVG) 
 
	IF (LNHDYN) THEN 
		PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MSPD)=& 
		&PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MSPD)& 
		 &+ZPDSIC(1:NEDLST,1:NFLEVG) 
 
		PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MSVD)=& 
		&PGT3GMV(1:NEDLST,1:NFLEVG,YT0%MSVD)& 
 		&+ZVDSIC(1:NEDLST,1:NFLEVG) 
 
	ENDIF 
 
	PGT3GMVS(1:NEDLST,YT0%MSP)=& 
	&PGT3GMVS(1:NEDLST,YT0%MSP)& 
	&+ZSPSIC(1:NEDLST) 
 
 ENDIF 
 
!-------------------------------------------------------------------- 
!     2.  COUPLING 
! about GT1GMV
DO JLEV=1,NFLEVG 
! U-component 
   PGT1GMV(1:NEDLST,JLEV,YT0%MU)=& 
   &(_ONE_-PALFA(1:NEDLST,IALFU))*&
   & PGT1GMV(1:NEDLST,JLEV,YT0%MU)+& 
   &PALFA(1:NEDLST,IALFU) * PGT3GMV(1:NEDLST,JLEV,YT0%MU) 

! V-component 
   PGT1GMV(1:NEDLST,JLEV,YT0%MV)=& 
   &(_ONE_-PALFA(1:NEDLST,IALFU))*&
   & PGT1GMV(1:NEDLST,JLEV,YT0%MV)+& 
   &PALFA(1:NEDLST,IALFU) * PGT3GMV(1:NEDLST,JLEV,YT0%MV) 
 
! Temperature 
   PGT1GMV(1:NEDLST,JLEV,YT0%MT) =& 
   &(_ONE_-PALFA(1:NEDLST,IALFT))* &
   &PGT1GMV(1:NEDLST,JLEV,YT0%MT) +& 
     &PALFA(1:NEDLST,IALFT) * PGT3GMV(1:NEDLST,JLEV,YT0%MT) 
 
    IF (LNHDYN) THEN 
! Pressure departure      
     PGT1GMV(1:NEDLST,JLEV,YT0%MSPD)=&
     &(_ONE_-PALFA(1:NEDLST,IALPD))* &
     & PGT1GMV(1:NEDLST,JLEV,YT0%MSPD)+& 
     &PALFA(1:NEDLST,IALPD) *  PGT3GMV(1:NEDLST,JLEV,YT0%MSPD) 
 
! Vertical divergence    
   PGT1GMV(1:NEDLST,JLEV,YT0%MSVD)=&
   &(_ONE_-PALFA(1:NEDLST,IALVD))*&
   &  PGT1GMV(1:NEDLST,JLEV,YT0%MSVD)+& 
   &PALFA(1:NEDLST,IALVD) *  PGT3GMV(1:NEDLST,JLEV,YT0%MSVD) 
          
    ENDIF 
ENDDO
! about GT1GMVS 
  PGT1GMVS(1:NEDLST,YT0%MSP)=& 
  &(_ONE_-PALFA(1:NEDLST,IALFP))* PGT1GMVS(1:NEDLST,YT0%MSP)+& 
  &PALFA(1:NEDLST,IALFP) * PGT3GMVS(1:NEDLST,YT0%MSP) 

 
! about GT1GFL
 	DO JFLD=1,NDIMCPL
         DO JLEV=1, NFLEVG	
        PGT1GFL(1:NEDLST,JLEV,JFLD)=&
        &(_ONE_-PALFA(1:NEDLST,IALFQ))*&
        &  PGT1GFL(1:NEDLST,JLEV,JFLD)+& 
        &PALFA(1:NEDLST,IALFQ) *PGT3GFL(1:NEDLST,JLEV,JFLD) 
	 
	 ENDDO
        ENDDO
RETURN 
END SUBROUTINE ESRLXT1 
