SUBROUTINE ESC2R(KTIMLEV,PGT3GMV,PGT3GMVS,PGT3GFL,KLON)

!**** *ESC2R* - Read in Lage scale gidpoint/spectal data 
 
!     Pupose : Read in Lage scale gidpoint/spectal data 
!     -------   Intepolate in time, and put in "local to a task" 
!                GT3GMV,GT3GMVS, GT3GFL. 
 
!**   Inteface : 
!     ---------- 
!       *CALL* *ESC2R(....) 
 
!     Explicit aguments : 
!     ------------------- 
!        KTIMLEV : 0, 1 o 9 if called fom time t0, t1 ot t9 esp. 
!        PGT3GMV : GMV
!        PGT3GMVS: GMVS
!        PGT3GFL : GFL
!        KLON    : horizontal dimension of grid-point arrays.

!     Implicit aguments :  A few ... 
!     ------------------- 
!     Method. 
!     ------ 
!     Extenals. None 
!     --------- 
!     Refeence. 
!     --------- 
!     Documentation of ARPEGE/ALADIN 
!     Autho. 
!     ------ 
!        V. Ducocq  *CNRM/GMAP*  METEO-FRANCE 
 
!     Modifications. 
!     ------------- 
!        Oiginal : 92-04-16 
!          G. Radnoti: 94-01-14 including linea intepolation to time t1 
!          V. Ivanovici: 94-06-23 coection of the wights fo the backwad 
!                                 integation duing DFI 
!          Modified : 95-06-03  F90-LD 
!          Modified : 96-06-11  L.D. ->AL06 
!ms        Modified : 97-05-??  M.Sioka : incemental DFI fo LELAM 
!          Modified : 97-09-05  D.Dvoak -> quadatic intepolation of LBC 
!          Modified : 98-11-19  C.Fische: cleaning 
!        R. El Khatib 99-04-07 : spectal aspect + cleanups 
!             C. Soci 00-04-05 : bounday data petubations added 
!          Modified : 02-09-11 : C. Moussy(JMA): KTIMLEV=9 fo tendency coupling  
!          Modified : 03-04-03 : P.Temonia: implement Radnoti's new coupling design 
!          Modified : 03-10-01 : C.Moussy fill GT3GMV, GT3GMVS, GT3GFL instead of 
!                             PDATA by GMVCPL,GMVSCPL,GFLCPL instead 
!                             of GT3BUF
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O.Spaniel     Oct-2004 cleaning AL29
!        Y.Seity       Sept-2006 OMP optimisations from NEC
!---------------------------------------------------------------------- 
 
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
 
USE YOMDIM    ,ONLY : NFLEVG
USE YEMGT3B   ,ONLY : GMVCPL, GMVSCPL, GFLCPL
USE YEMDYN    ,ONLY : NEFRCL , NDIMCPL
USE YEMCT0    ,ONLY : LQCPL    ,LRDLSG    
USE YEMCT3    ,ONLY : EWB1     ,EWB2     ,LESWLS, NETLS1 
USE YOMCT0    ,ONLY : NCONF,   LTENC    ,LALLTC 
USE YOMCT2    ,ONLY : NSTAR2 
USE YOMCT3    ,ONLY : NSTEP 
USE YOMDYN    ,ONLY : TSTEP 
USE YOMINI    ,ONLY : LBIAS  
USE YOMGMV    ,ONLY : YT0 
 
!---------------------------------------------------------------------- 

IMPLICIT NONE 
 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTIMLEV 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGT3GMV(KLON,NFLEVG,YT0%NDIM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGT3GMVS(KLON,YT0%NDIMS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGT3GFL(KLON,NFLEVG,NDIMCPL) 

!---------------------------------------------------------------------- 

!     ISWP0 : stat adess of 1st coupling data in  GMVCPL,GMVCPLS,GMVGFL
!     ISWP1 : stat adess of 1st o 2nd GMVCPL,GMVCPLS,GMVGFL
!     ISWP2 : stat adess of last coupling data in GMVCPL,GMVCPLS,GMVGFL
INTEGER(KIND=JPIM) ::  ISWAP1, ISWAP2, ISWAP3, ISWP0, ISWP1, ISWP2
           
REAL(KIND=JPRB) :: ZINC, ZWB0, ZWB1, ZWB2, ZWB3 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!---------------------------------------------------------------------- 

#include "abor1.intfb.h"
 
!---------------------------------------------------------------------- 
IF (LHOOK) CALL DR_HOOK('ESC2R',0,ZHOOK_HANDLE)
!---------------------------------------------------------------------- 
 
!     1.     PREPARATIONS 
!            ------------ 

IF (KTIMLEV == 9.AND.(.NOT.LTENC)) THEN 
  CALL ABOR1('ESC2R : ABOR1 CALLED: KTIMLEV == 9.AND.(.NOT.LTENC)') 
ENDIF 

!     1.1 Size of a coupling dataset 
!         -------------------------- 

!     1.2 Adesses of the coupling datasets 
!         --------------------------------- 
 
IF (LQCPL) THEN 
  ISWP0=1
  ISWP1=2
  ISWP2=3
ELSE 
  IF (LESWLS) THEN 
    ISWAP1=2
    ISWAP2=1
  ELSE 
    ISWAP1=1
    ISWAP2=2
  ENDIF 
  ISWAP3=3
ENDIF 
 
!     1.3 Time management 
!         --------------- 
 
IF ( NCONF /= 701 ) THEN 
  IF (LQCPL) THEN 
    IF (KTIMLEV == 0)THEN 
      ZWB2=EWB2 
    ELSEIF(KTIMLEV == 1) THEN 
      IF (TSTEP > 0.0_JPRB) THEN 
        ZWB2=EWB2+1.0_JPRB 
      ELSE 
        ZWB2=EWB2-1.0_JPRB 
      ENDIF 
    ELSEIF(KTIMLEV == 9) THEN 
      IF (NSTEP == NETLS1) THEN 
        CALL ABOR1('ESC2R : ABOR1 CALLED: NSTEP == NETLS1 and KTIMLEV == 9') 
      ELSEIF (TSTEP > 0.0_JPRB) THEN 
        ZWB2=EWB2-1.0_JPRB 
      ELSE 
        ZWB2=EWB2+1.0_JPRB 
      ENDIF  
    ELSE 
      CALL ABOR1('ESC2R : INTERNAL ERROR KTIMLEV') 
    ENDIF 
    ZWB1=ZWB2**2 
    ZWB0=1.0_JPRB 
  ELSE 
    IF (KTIMLEV == 0) THEN 
      ZWB1=EWB1 
      ZWB2=EWB2 
      ZWB3=0.0_JPRB 
    ELSEIF(KTIMLEV == 1) THEN 
      IF (TSTEP > 0.0_JPRB) THEN 
        ZINC=1.0_JPRB/REAL(NEFRCL,JPRB) 
      ELSE 
        ZINC=-1.0_JPRB/REAL(NEFRCL,JPRB) 
      ENDIF 
      IF (LBIAS) THEN 
!ms           incemental DFI => extapolation fowad => ZINC vice vesa 
        ZINC=-1.0_JPRB*ZINC 
      ENDIF 
      ZWB1=EWB1-ZINC 
      ZWB2=EWB2+ZINC 
      ZWB3=0.0_JPRB 
    ELSEIF(KTIMLEV == 9) THEN 
      IF (NSTEP == NSTAR2.OR.(NSTEP == NETLS1.AND..NOT.LALLTC)) THEN 
        CALL ABOR1('ESC2R : ABOR1 CALLED: should not be called with KTIMLEV == 9') 
      ELSEIF(TSTEP > 0.0_JPRB) THEN 
        IF (NSTEP == NETLS1) THEN 
          ZWB3=1.0_JPRB/REAL(NEFRCL,JPRB) 
          ZWB1=1.0_JPRB-ZWB3 
          ZWB2=0.0_JPRB 
        ELSE 
          ZINC=-1.0_JPRB/REAL(NEFRCL,JPRB) 
          IF (LBIAS) THEN 
            ZINC=-ZINC 
          ENDIF 
          ZWB1=EWB1-ZINC 
          ZWB2=EWB2+ZINC 
          ZWB3=0.0_JPRB 
        ENDIF 
      ELSE 
        ZINC=1.0_JPRB/REAL(NEFRCL,JPRB) 
        IF (LBIAS) THEN 
          ZINC=-ZINC 
        ENDIF 
        ZWB1=EWB1-ZINC 
        ZWB2=EWB2+ZINC 
        ZWB3=0.0_JPRB 
      ENDIF  
    ELSE 
      CALL ABOR1('ESC2R : INTERNAL ERROR KTIMLEV') 
    ENDIF 
  ENDIF 
ENDIF 
 
!     2.     COMPUTE LARGE SCALE DATA 
!            ------------------------ 

!       2.1 Gridpoint data 
!           -------------- 
 
IF (NCONF == 701) THEN  
!$OMP parallel
!$OMP workshare
  PGT3GMV(1:KLON,1:NFLEVG,1:YT0%NDIM)=          &
   & GMVCPL(1:KLON,1:NFLEVG,1:YT0%NDIM,ISWAP2)   
!$OMP end workshare nowait

!$OMP workshare
  PGT3GMVS(1:KLON,1:YT0%NDIMS)= &
   & GMVSCPL(1:KLON,1:YT0%NDIMS,ISWAP2)   
!$OMP end workshare nowait
     
!$OMP workshare
  PGT3GFL(1:KLON,1:NFLEVG,1:NDIMCPL)= &
   & GFLCPL(1:KLON,1:NFLEVG,1:NDIMCPL,ISWAP2)   
!$OMP end workshare
 
!$OMP end parallel
ELSE 
  IF (LQCPL) THEN        
!$OMP parallel
!$OMP workshare
    PGT3GMV(1:KLON,1:NFLEVG,1:YT0%NDIM)= &
     & ZWB0*GMVCPL(1:KLON,1:NFLEVG,1:YT0%NDIM,ISWP0)+ &
     & ZWB1*GMVCPL(1:KLON,1:NFLEVG,1:YT0%NDIM,ISWP1)+ &
     & ZWB2*GMVCPL(1:KLON,1:NFLEVG,1:YT0%NDIM,ISWP2)   
!$OMP end workshare nowait
 
!$OMP workshare
    PGT3GMVS(1:KLON,1:YT0%NDIMS)= &
     & ZWB0*GMVSCPL(1:KLON,1:YT0%NDIMS,ISWP0)+ &
     & ZWB1* GMVSCPL(1:KLON,1:YT0%NDIMS,ISWP1)+ &
     & ZWB2* GMVSCPL(1:KLON,1:YT0%NDIMS,ISWP2)   
!$OMP end workshare nowait
 
!$OMP workshare
    PGT3GFL(1:KLON,1:NFLEVG,1:NDIMCPL)= &
     & ZWB0*GFLCPL(1:KLON,1:NFLEVG,1:NDIMCPL,ISWP0)+ &
     & ZWB1* GFLCPL(1:KLON,1:NFLEVG,1:NDIMCPL,ISWP1)+ &
     & ZWB2* GFLCPL(1:KLON,1:NFLEVG,1:NDIMCPL,ISWP2)   
!$OMP end workshare
 
!$OMP end parallel
  ELSE 
    IF(.NOT.LRDLSG) THEN 
      IF (LTENC.AND.LALLTC) THEN 
!$OMP parallel
!$OMP workshare
        PGT3GMV(1:KLON,1:NFLEVG,1:YT0%NDIM)= &
         & ZWB1*GMVCPL(1:KLON,1:NFLEVG,1:YT0%NDIM,ISWAP1)+ &
         & ZWB2*GMVCPL(1:KLON,1:NFLEVG,1:YT0%NDIM,ISWAP2)+ &
         & ZWB3*GMVCPL(1:KLON,1:NFLEVG,1:YT0%NDIM,ISWAP3)   
!$OMP end workshare nowait
 
!$OMP workshare
        PGT3GMVS(1:KLON,1:YT0%NDIMS)= &
         & ZWB1*GMVSCPL(1:KLON,1:YT0%NDIMS,ISWAP1)+ &
         & ZWB2*GMVSCPL(1:KLON,1:YT0%NDIMS,ISWAP2)+ &
         & ZWB3*GMVSCPL(1:KLON,1:YT0%NDIMS,ISWAP3)   
!$OMP end workshare nowait
 
!$OMP workshare
        PGT3GFL(1:KLON,1:NFLEVG,1:NDIMCPL)= &
         & ZWB1*GFLCPL(1:KLON,1:NFLEVG,1:NDIMCPL,ISWAP1)+ &
         & ZWB2*GFLCPL(1:KLON,1:NFLEVG,1:NDIMCPL,ISWAP2)+ &
         & ZWB3*GFLCPL(1:KLON,1:NFLEVG,1:NDIMCPL,ISWAP3)   
!$OMP end workshare
 
!$OMP end parallel
      ELSE 
!$OMP parallel
!$OMP workshare
        PGT3GMV(1:KLON,1:NFLEVG,1:YT0%NDIM)= &
         & ZWB1*GMVCPL(1:KLON,1:NFLEVG,1:YT0%NDIM,ISWAP1)+ &
         & ZWB2*GMVCPL(1:KLON,1:NFLEVG,1:YT0%NDIM,ISWAP2)   
!$OMP end workshare nowait
 
!$OMP workshare
        PGT3GMVS(1:KLON,1:YT0%NDIMS)= &
         & ZWB1*GMVSCPL(1:KLON,1:YT0%NDIMS,ISWAP1)+ &
         & ZWB2*GMVSCPL(1:KLON,1:YT0%NDIMS,ISWAP2)   
!$OMP end workshare nowait
 
!$OMP workshare
        PGT3GFL(1:KLON,1:NFLEVG,1:NDIMCPL)= &
         & ZWB1*GFLCPL(1:KLON,1:NFLEVG,1:NDIMCPL,ISWAP1)+ &
         & ZWB2*GFLCPL(1:KLON,1:NFLEVG,1:NDIMCPL,ISWAP2)   
!$OMP end workshare
 
!$OMP end parallel
      ENDIF 
    ELSE 
        
      CALL ABOR1(' GT3GRD not used')

    ENDIF 
  ENDIF 
ENDIF 

!---------------------------------------------------------------------- 
IF (LHOOK) CALL DR_HOOK('ESC2R',1,ZHOOK_HANDLE)
END SUBROUTINE ESC2R
