SUBROUTINE ELSWA3 
 
!**** ELSWA3 
!     ------- 
 
!     Purpose. Tranferrring the spectral state variable to an array 
!     -------- holding the grid-point E+I area of all type 0 variables 
!              splitted in packets suitable for scan2m scanning 
!              and holding <eta star> as spectral coefficients in case 
!              radiative upper boundary condition on departure from 
!              coupling files is active. 
 
!**   Interface. 
!     ---------- 
 
!        Explicit arguments : 
!        -------------------- 
!               None. 
 
!        Implicit arguments :  Dimensions, I/O parameters, scanning parameters 
!        --------------------  many control varaibles 
 
!     Method. 
!     -------
 
!     Externals. 
!     ---------- 

!     Reference. 
!     ---------- 
!        Arpege/Aladin documentation and also documentation of Arepeg/IFS 
 
!     Author. 
!     ------- 
!      Alain Joly, CNRM/GMAP 
!      2/10/92, original no-I/O version 
 
!     Modifications. 
!     -------------- 
!      Modified 01-03-19 : G. Radnoti: significant rewriting 
!                          to be package-conform: filling GT3BUF done below 
!                          the package (true passed to etransinvh means that), 
!                          after that only RUBC business + ERDLSGRAD 
!      R. El Khatib : 01-12-06 Cleaning sm variables                            
!      Modified 02-03-22 : A. Bogatchev: remove reference for NFFTCR,NUBLITB, 
!                          NUBLITD,NSLBR 
!      Modified 02-09-30 : P. Smolikova - interface to SC2CGAP for d4 in NH 
!      Modified 03-04-03 : P. Termonia: implement Radnoti's new coupling design  
!      Modified 03-05-07 : R. Brozkova: read upper air grid-point buffer 
!      Modified 03-10-01 : C. Moussy  :  allocation of ZGT3GMV, ZGT3GMVS, ZGT3GFL
!                          and fill them with GMV, GMVS,GFL
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified 07-07-04 : R. Radu : optional spectral coupling
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!     ------------------------------------------------------------------ 
 
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
 
USE YOMLUN   , ONLY : NULOUT 
USE YOMDIM   , ONLY : NFLEVG ,NPROMA   ,NGPBLKS,     &
 & NDLUXG, NDGUXG  ,NSPEC2, NS3D  ,NFD2D  ,NFLEVL    
USE YEMDIM   , ONLY : NBZONL, NBZONG 
USE YOMCT0   , ONLY : NCONF    
USE YOMDYN   , ONLY : NRUBC 
USE YOMSP    , ONLY : SPA3     ,SPA2
USE YOM_YGFL , ONLY : YGFL     ,YGFLC
USE YOMGFL   , ONLY : GFL
USE YOMGMV   , ONLY : GMV      ,GMVS
USE ELBC0A_MOD,ONLY : LQCPL    ,LTENC    ,LALLTC   ,LRDLSG   ,LESPCPL  ,LSPTENC
USE ELBC0B_MOD,ONLY : NEFRCL   ,NDIMCPL  ,NEDLST   ,NIND_LIST,NIND_LEN ,&
 & YYTGMVCPL,MGMV0    ,YYTGMVSCPL,MGMVS0   ,GMVCPL   ,GMVSCPL  ,GFLCPL   ,&
 & GMVSTENC ,GT3SPBUF
USE ELBC3_MOD, ONLY : NDD01    ,LESWLS

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) ::  IFLD, JF, JLEV
INTEGER(KIND=JPIM) ::  ICPL, JIND, IPROMA, JGPBLKS, JFL

INTEGER(KIND=JPIM) ::  IFLD, JF, JLEV, JS
 
INTEGER(KIND=JPIM) ::  ICPL, IND, JPROMA, JGPBLKS, ILONG, ILATG,JFL  

REAL(KIND=JPRB), ALLOCATABLE ::   ZGT3GMV(:,:,:),ZGT3GMVS(:,:),ZGT3GFL(:,:,:) 
REAL(KIND=JPRB), ALLOCATABLE ::   ZSP3(:,:)
 
CHARACTER (LEN = 9) ::  CLCONF 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------ 

#include "abor1.intfb.h"
#include "epak3w.intfb.h"
#include "erdlsgrad.intfb.h"
#include "etransinvh.intfb.h"
#include "epak3wsp.intfb.h"
 
!     ------------------------------------------------------------------ 
IF (LHOOK) CALL DR_HOOK('ELSWA3',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------ 
 
!     0.     GREETINGS PRINTS OUT 
!            -------------------- 
 
WRITE (NULOUT,*) ' ' 
WRITE (NULOUT,*) ' == ELSWA3 == ARPEGE ALADIN COUPLING SET-UP' 
WRITE (NULOUT,*) ' ' 
WRITE (NULOUT,*) ' ' 
 
!     1.     GENERAL SETUP 
!            ------------- 
CLCONF='0AA000000' 
 
CALL ETRANSINVH(CLCONF) 
 
IF (NRUBC > 0) THEN 
  CALL ABOR1('ELSWA3: NRUBC >0  not implemented ')  
ENDIF 
    
ALLOCATE(ZGT3GMV(NEDLST,NFLEVG,YT0%NDIM)) 
ALLOCATE(ZGT3GMVS(NEDLST,YT0%NDIMS)) 
ALLOCATE(ZGT3GFL(NEDLST,NFLEVG,NDIMCPL)) 
IF (LESPCPL) ALLOCATE(ZSP3(NSPEC2,NS3D*NFLEVL+NFD2D))
 
IND=0 
DO JGPBLKS=1,NGPBLKS 
  DO JPROMA=1,NPROMA 
    IF (NLATGPP(JPROMA,JGPBLKS) > 0) THEN 
      ILATG=NLATGPP(JPROMA,JGPBLKS) 
      ILONG=NLONGPP(JPROMA,JGPBLKS) 
      IF (ILONG <= NBZONL.OR.ILONG > NDLUXG-NBZONL &
         & .OR.ILATG <= NBZONG.OR.ILATG > NDGUXG-NBZONG) THEN   
        IND=IND+1 
        ZGT3GMV(IND,1:NFLEVG,1:YT0%NDIM)= &
         & GMV(JPROMA,1:NFLEVG,1:YT0%NDIM,JGPBLKS)     
        ZGT3GMVS(IND,1:YT0%NDIMS)=GMVS(JPROMA,1:YT0%NDIMS,JGPBLKS) 
        ICPL=0 
        DO JFL=1,YGFL%NUMFLDS 
          IF (YGFLC(JFL)%NCOUPLING==1) THEN 
          ! if we couple in a normal way
            ICPL=ICPL+1 
            ZGT3GFL(IND,1:NFLEVG,ICPL)= &
             & GFL(JPROMA,1:NFLEVG,YGFLC(JFL)%MP,JGPBLKS)   
          ELSEIF (YGFLC(JFL)%NCOUPLING==-1) THEN
          ! or if we couple with a refence value for coupling
            ICPL=ICPL+1
            ZGT3GFL(IND,1:NFLEVG,ICPL)=YGFLC(JFL)%REFVALC
          ENDIF 
        ENDDO 
      ENDIF 
    ENDIF 
  ENDDO 
ENDDO 
CALL EPAK3W(ZGT3GMV,ZGT3GMVS,ZGT3GFL) 

! Spectral Nudging
IF (LESPCPL) THEN
  ! copy the content of SPA3 and Ps from SPA2 into ZSP3
  IFLD=0
  DO JF=1,NS3D
    DO JLEV=1,NFLEVL
      IFLD=IFLD+1
      DO JS=1,NSPEC2
        ZSP3(JS,IFLD)=SPA3(JLEV,JS,JF)
      ENDDO
    ENDDO
  ENDDO
  DO JF=1,NFD2D
    IFLD=IFLD+1
    DO JS=1,NSPEC2
      ZSP3(JS,IFLD)=SPA2(JS,JF)
    ENDDO
  ENDDO

  ! ky: externalisable part of spectral nudging.
  CALL EPAK3WSP(NSPEC2,IFLD,LESWLS,LSPTENC,ZSP3,GT3SPBUF)

  DEALLOCATE(ZSP3)
ENDIF

DEALLOCATE(ZGT3GFL)
DEALLOCATE(ZGT3GMV) 
DEALLOCATE(ZGT3GMVS)  
 
IF (LRDLSG .AND. NCONF==1) THEN 
  CALL ERDLSGRAD 
ENDIF 
 
!     4.     COMPUTATION OF SPECTRAL GEOPOTENTIAL ON TOP OF ATMOSPHERE 
!            --------------------------------------------------------- 
 
IF (NRUBC == 2) THEN  
  CALL ABOR1('ELSWA3: NRUBC=2  not implemented ')  
ENDIF 
 
!--------------------------------------------------------------------- 
 
IF (LHOOK) CALL DR_HOOK('ELSWA3',1,ZHOOK_HANDLE)
END SUBROUTINE ELSWA3 
