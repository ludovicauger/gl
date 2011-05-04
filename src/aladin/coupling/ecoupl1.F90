SUBROUTINE ECOUPL1 

!**** *ECOUPL1* - Control routine for t1 coupling (caller of elscot1) 

!     Purpose.   Calls t1 coupling  
!     -------- 

!**   Interface. 
!     ---------- 
!        *CALL* *ECOUPL1 () 

!     Author. 
!     ------- 
!       G. Radnoti 
!       Original : 01-03-12 

!     Modifications. 
!      G. Radnoti 19-11-01: bug correction: mandatory argument kptrgp 
!      P.Smolikova 02-09-30 : interface to SC2CGAP for d4 in NH 
!      P. Termonia 03-04-03: implement Radnoti's new coupling design 
!      A. Bogatchev : 03-05-01 B-level - no modification 
!      R. Brozkova 03-05-17: implement coupling of GPUA arrays 
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      C. Moussy   03-10-01:  allocation ZGT1GMV, ZGT1GMVS, ZGT1GFL, and 
!                            fill with GMVT1, GMVST1, GFLT1
!      R. Brozkova 05-07-20: implement coupling of "X" divergence term 
!      Y. Seity    06-09-25: merge NEC optimisations
!      F. Vana     08-09-08: merge NEC optimisations
!      K. Yessad   May 2009: big cleaning.
!      K. Yessad   May 2010: Reorganise code to allow future externalisation.
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
! ----------------------------------------------------------------------------
 
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
 
USE YOMCT0   , ONLY : NCONF
USE YOMDIM   , ONLY : NFLEVG   ,NGPBLKS  ,NPROMA   ,NDLUXG   ,NDGUXG   ,NUNDEFLD
USE YEMDIM   , ONLY : NBZONL   ,NBZONG 
USE YOM_YGFL , ONLY : YGFL     ,YGFLC 
USE YOMGFL   , ONLY : GFL      ,GFLT1 
USE YOMGMV   , ONLY : GMVT1    ,GMVT1S   ,YT1      ,YT0 
USE ELBC0A_MOD,ONLY : NECOTL
USE ELBC0B_MOD,ONLY : NDIMCPL  ,NEDLST   ,GMGT3    ,EALFAGT3 ,NLATGPP  , &
 & NLONGPP  ,NGALEF
 
! ----------------------------------------------------------------------------

IMPLICIT NONE 
 
INTEGER(KIND=JPIM) :: JGPBLKS,IPROMA,JROMA,ILATG,ILONG,IND,ICPL,JFL,JLEV,JIND
INTEGER(KIND=JPIM) :: index_list(NPROMA,NGPBLKS), index_len(0:NGPBLKS) ! NEC jh
INTEGER(KIND=JPIM) :: ITIMLEV

! Use automatic arrays instead - NEC jh
REAL(KIND=JPRB)  :: ZGT1GMV(NEDLST,NFLEVG,YT0%NDIM), ZGT1GMVS(NEDLST,YT0%NDIMS)
REAL(KIND=JPRB)  :: ZGT1GFL(NEDLST,NFLEVG,NDIMCPL)
REAL(KIND=JPRB)  :: ZGT3GMV(NEDLST,NFLEVG,YT0%NDIM), ZGT3GMVS(NEDLST,YT0%NDIMS)
REAL(KIND=JPRB)  :: ZGT3GFL(NEDLST,NFLEVG,NDIMCPL)

LOGICAL ::   LLNO_TIME_INTER

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ----------------------------------------------------------------------------

#include "eseimpls.intfb.h"
#include "esc2r.intfb.h"
#include "esrlxt1.intfb.h"

! ----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ECOUPL1',0,ZHOOK_HANDLE)
! ----------------------------------------------------------------------------

!*     1. INITIALIZE GT3 
!         --------------
 
ITIMLEV=1
LLNO_TIME_INTER=(NECOTL /= -1).AND.(NCONF == 401.OR. &
 & NCONF == 501.OR.NCONF == 601)
 
IF (.NOT.LLNO_TIME_INTER) THEN
  ! ky: externalisable part of coupling.
  CALL ESC2R(ITIMLEV,ZGT3GMV,ZGT3GMVS,ZGT3GFL,NEDLST)
ENDIF

!------------------------------------------------------------------------------

!*     2. COMPUTE LINEAR TERMS, ADD THEM TO (ZGT3GMV,ZGT3GMVS,ZGT3GFL).
!         -------------------------------------------------------------

! ky: non-externalisable part of coupling.
CALL ESEIMPLS(GMGT3,ZGT3GMV,ZGT3GMVS)

!------------------------------------------------------------------------------

!*     3. FILL (ZGT1GMV,ZGT1GMVS,ZGT1GFL) from (GMVT1,GMVT1S,GFLT1).
!         ----------------------------------------------------------

CALL GSTATS(1847,0)
 
! initialization by a large negative number         
!$OMP parallel
!$OMP workshare
ZGT1GMV(1:NEDLST,1:NFLEVG,1:YT0%NDIM)=-9999     
!$OMP end workshare
!$OMP workshare
ZGT1GMVS(1:NEDLST,1:YT0%NDIMS)=-9999
!$OMP end workshare
!$OMP workshare
ZGT1GFL(1:NEDLST,1:NFLEVG,1:NDIMCPL)=-9999  
!$OMP end workshare

! Build up list - NEC jh
!$OMP do private(IND,ILATG,ILONG)
DO JGPBLKS=1,NGPBLKS 
  IND=0 
  DO JROMA=1,NPROMA 
    IF (NLATGPP(JROMA,JGPBLKS) > 0) THEN 
      ILATG=NLATGPP(JROMA,JGPBLKS) 
      ILONG=NLONGPP(JROMA,JGPBLKS) 
        
      IF (ILONG <= NBZONL.OR.ILONG > NDLUXG-NBZONL.OR.&
         & ILATG <= NBZONG.OR.ILATG > NDGUXG-NBZONG) THEN   
                      
        IND=IND+1 
        index_list(IND,JGPBLKS) = JROMA
      ENDIF
    ENDIF
  ENDDO

  index_len(JGPBLKS) = IND

ENDDO
!$OMP end parallel

! sum up length - NEC jh
index_len(0) = 0
DO JGPBLKS=2,NGPBLKS
  index_len(JGPBLKS) = index_len(JGPBLKS) + index_len(JGPBLKS-1)
ENDDO

!$OMP parallel
! inner loop restructured to use index_list - NEC jh

!$OMP do private(IPROMA,ICPL,JLEV) schedule(dynamic,1)
DO JGPBLKS=1,NGPBLKS 

  ! fill ZGT1GMV from GMVT1 fields.
  IF (     YT1%MU   /= NUNDEFLD &
   & .AND. YT1%MV   /= NUNDEFLD &
   & .AND. YT1%MT   /= NUNDEFLD &
   & .AND. YT1%MSPD /= NUNDEFLD &
   & .AND. YT1%MSVD /= NUNDEFLD &
   & .AND. YT1%MNHX /= NUNDEFLD ) THEN
!cdir noloopchg
    DO JLEV=1,NFLEVG
!cdir nodep
      DO JIND=index_len(JGPBLKS-1)+1,index_len(JGPBLKS)
        IPROMA=index_list(JIND-index_len(JGPBLKS-1),JGPBLKS)
        ZGT1GMV(JIND,JLEV,YT0%MU)=GMVT1(IPROMA,JLEV,YT1%MU,JGPBLKS)     
        ZGT1GMV(JIND,JLEV,YT0%MV)=GMVT1(IPROMA,JLEV,YT1%MV,JGPBLKS)    
        ZGT1GMV(JIND,JLEV,YT0%MT)=GMVT1(IPROMA,JLEV,YT1%MT,JGPBLKS)       
        ZGT1GMV(JIND,JLEV,YT0%MSPD)=GMVT1(IPROMA,JLEV,YT1%MSPD,JGPBLKS)     
        ZGT1GMV(JIND,JLEV,YT0%MSVD)=GMVT1(IPROMA,JLEV,YT1%MSVD,JGPBLKS)      
        ZGT1GMV(JIND,JLEV,YT0%MNHX)=GMVT1(IPROMA,JLEV,YT1%MNHX,JGPBLKS)      
      ENDDO 
    ENDDO 
  ELSE
!cdir noloopchg
    DO JLEV=1,NFLEVG
!cdir nodep
      DO JIND=index_len(JGPBLKS-1)+1,index_len(JGPBLKS)
        IPROMA=index_list(JIND-index_len(JGPBLKS-1),JGPBLKS)
        IF (YT1%MU /= NUNDEFLD) THEN            
          ZGT1GMV(JIND,JLEV,YT0%MU)=GMVT1(IPROMA,JLEV,YT1%MU,JGPBLKS)     
        ENDIF
        IF (YT1%MV /= NUNDEFLD) THEN   
          ZGT1GMV(JIND,JLEV,YT0%MV)=GMVT1(IPROMA,JLEV,YT1%MV,JGPBLKS)    
        ENDIF 
        IF (YT1%MT /= NUNDEFLD) THEN   
          ZGT1GMV(JIND,JLEV,YT0%MT)=GMVT1(IPROMA,JLEV,YT1%MT,JGPBLKS)       
        ENDIF 
        IF (YT1%MSPD /= NUNDEFLD) THEN       
          ZGT1GMV(JIND,JLEV,YT0%MSPD)=GMVT1(IPROMA,JLEV,YT1%MSPD,JGPBLKS)     
        ENDIF 
        IF (YT1%MSVD /= NUNDEFLD) THEN   
          ZGT1GMV(JIND,JLEV,YT0%MSVD)=GMVT1(IPROMA,JLEV,YT1%MSVD,JGPBLKS)      
        ENDIF 
        IF (YT1%MNHX /= NUNDEFLD) THEN   
          ZGT1GMV(JIND,JLEV,YT0%MNHX)=GMVT1(IPROMA,JLEV,YT1%MNHX,JGPBLKS)      
        ENDIF 
      ENDDO 
    ENDDO
  ENDIF ! YT1%M[X] /= NUNDEFLD
        
  ! fill ZGT1GMVS from GMVT1S fields.
  IF (YT1%MSP /= NUNDEFLD) THEN   
!cdir nodep
    DO JIND=index_len(JGPBLKS-1)+1,index_len(JGPBLKS)
      IPROMA=index_list(JIND-index_len(JGPBLKS-1),JGPBLKS)
      ZGT1GMVS(JIND,YT0%MSP)=GMVT1S(IPROMA,YT1%MSP,JGPBLKS)     
    ENDDO 
  ENDIF 

  ! fill ZGT1GFL from GFLT1 fields.
  ICPL=0 
!cdir noloopchg
  DO JFL=1,YGFL%NUMFLDS 
    IF (YGFLC(JFL)%NCOUPLING==1.OR.YGFLC(JFL)%NCOUPLING==-1) THEN 
      ICPL=ICPL+1
!cdir noloopchg
      DO JLEV=1,NFLEVG
!cdir nodep
        DO JIND=index_len(JGPBLKS-1)+1,index_len(JGPBLKS)
          IPROMA=index_list(JIND-index_len(JGPBLKS-1),JGPBLKS)
          ZGT1GFL(JIND,JLEV,ICPL)=GFLT1(IPROMA,JLEV,YGFLC(JFL)%MP1,JGPBLKS)   
        ENDDO          
      ENDDO 
    ENDIF 
  ENDDO 
ENDDO ! JGPBLKS
!$OMP end parallel

!------------------------------------------------------------------------------

!*     4. RELAXATION AND DOUBLY PERIODICISATION
!         -------------------------------------
 
! ky: externalisable part of coupling.
CALL ESRLXT1(NGALEF,EALFAGT3,ZGT3GMV,ZGT3GMVS,ZGT3GFL,ZGT1GMV, &
 & ZGT1GMVS,ZGT1GFL)

! ----------------------------------------------------------------------------

!*     5. UPDATE (GMVT1,GMVT1S,GFLT1) from (ZGT1GMV,ZGT1GMVS,ZGT1GFL).
!         ------------------------------------------------------------
 
! Orography was passed but never used, so pruned here 
! inner loop restructured to use index_list - NEC jh

! exchange loops and take some constant ifs out of vector loop

!$OMP parallel
!$OMP do private(IPROMA,ICPL) schedule(dynamic,1)
DO JGPBLKS=1,NGPBLKS 

  ! fill GMVT1 from ZGT1GMV fields.
  IF (     YT1%MU   /= NUNDEFLD &
   & .AND. YT1%MV   /= NUNDEFLD &
   & .AND. YT1%MT   /= NUNDEFLD &
   & .AND. YT1%MSPD /= NUNDEFLD &
   & .AND. YT1%MSVD /= NUNDEFLD &
   & .AND. YT1%MNHX /= NUNDEFLD ) THEN
!cdir noloopchg
    DO JLEV=1,NFLEVG
!cdir nodep
      DO JIND=index_len(JGPBLKS-1)+1,index_len(JGPBLKS)
        IPROMA=index_list(JIND-index_len(JGPBLKS-1),JGPBLKS)
        GMVT1(IPROMA,JLEV,YT1%MU,JGPBLKS)=ZGT1GMV(JIND,JLEV,YT0%MU)   
        GMVT1(IPROMA,JLEV,YT1%MV,JGPBLKS)=ZGT1GMV(JIND,JLEV,YT0%MV)   
        GMVT1(IPROMA,JLEV,YT1%MT,JGPBLKS)=ZGT1GMV(JIND,JLEV,YT0%MT)      
        GMVT1(IPROMA,JLEV,YT1%MSPD,JGPBLKS)=ZGT1GMV(JIND,JLEV,YT0%MSPD)    
        GMVT1(IPROMA,JLEV,YT1%MSVD,JGPBLKS)=ZGT1GMV(JIND,JLEV,YT0%MSVD)    
        GMVT1(IPROMA,JLEV,YT1%MNHX,JGPBLKS)=ZGT1GMV(JIND,JLEV,YT0%MNHX)    
      ENDDO 
    ENDDO 
  ELSE
!cdir noloopchg
    DO JLEV=1,NFLEVG
!cdir nodep
      DO JIND=index_len(JGPBLKS-1)+1,index_len(JGPBLKS)
        IPROMA=index_list(JIND-index_len(JGPBLKS-1),JGPBLKS)
        IF (YT1%MU /= NUNDEFLD) THEN                        
          GMVT1(IPROMA,JLEV,YT1%MU,JGPBLKS)=ZGT1GMV(JIND,JLEV,YT0%MU)   
        ENDIF 
        IF (YT1%MV /= NUNDEFLD) THEN              
          GMVT1(IPROMA,JLEV,YT1%MV,JGPBLKS)=ZGT1GMV(JIND,JLEV,YT0%MV)   
        ENDIF 
        IF (YT1%MT /= NUNDEFLD) THEN   
          GMVT1(IPROMA,JLEV,YT1%MT,JGPBLKS)=ZGT1GMV(JIND,JLEV,YT0%MT)      
        ENDIF 
        IF (YT1%MSPD /= NUNDEFLD) THEN                
          GMVT1(IPROMA,JLEV,YT1%MSPD,JGPBLKS)=ZGT1GMV(JIND,JLEV,YT0%MSPD)    
        ENDIF 
        IF (YT1%MSVD /= NUNDEFLD) THEN          
          GMVT1(IPROMA,JLEV,YT1%MSVD,JGPBLKS)=ZGT1GMV(JIND,JLEV,YT0%MSVD)    
        ENDIF 
        IF (YT1%MNHX /= NUNDEFLD) THEN          
          GMVT1(IPROMA,JLEV,YT1%MNHX,JGPBLKS)=ZGT1GMV(JIND,JLEV,YT0%MNHX)    
        ENDIF 
      ENDDO 
    ENDDO 
  ENDIF ! YT1%M[X] /= NUNDEFLD
       
  ! fill GMVT1S from ZGT1GMVS fields.
  IF (YT1%MSP /= NUNDEFLD) THEN         
!cdir nodep
    DO JIND=index_len(JGPBLKS-1)+1,index_len(JGPBLKS)
      IPROMA=index_list(JIND-index_len(JGPBLKS-1),JGPBLKS)
      GMVT1S(IPROMA,YT1%MSP,JGPBLKS)=ZGT1GMVS(JIND,YT0%MSP)   
    ENDDO 
  ENDIF 
                          
  ! fill GFLT1 from ZGFLGMV fields.
  ICPL=0 
!cdir noloopchg
  DO JFL=1,YGFL%NUMFLDS 
    IF (.NOT.(YGFLC(JFL)%NCOUPLING==0)) THEN 
      ICPL=ICPL+1
!cdir noloopchg
      DO JLEV=1,NFLEVG
!cdir nodep
        DO JIND=index_len(JGPBLKS-1)+1,index_len(JGPBLKS)
          IPROMA=index_list(JIND-index_len(JGPBLKS-1),JGPBLKS)
          GFLT1(IPROMA,JLEV,YGFLC(JFL)%MP1,JGPBLKS)=ZGT1GFL(JIND,JLEV,ICPL)   
        ENDDO 
      ENDDO 
    ENDIF
  ENDDO 
ENDDO ! JGPBLKS

! "time stepping" for coupled grid-point GFL fields.
!$OMP do
DO JFL=1,YGFL%NUMFLDS
  IF(YGFLC(JFL)%LGP.AND.YGFLC(JFL)%LT1) THEN
    IF (.NOT.(YGFLC(JFL)%NCOUPLING==0)) THEN
      GFL(:,:,YGFLC(JFL)%MP,:) = GFLT1(:,:,YGFLC(JFL)%MP1,:)
    ENDIF
  ENDIF
ENDDO
!$OMP end parallel

CALL GSTATS(1847,1)

! ----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ECOUPL1',1,ZHOOK_HANDLE)
END SUBROUTINE ECOUPL1 
