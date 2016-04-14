SUBROUTINE SUEJBDAT96(YDGEOMETRY,CDJBTYPE,KPRT,PCOVTPS,PCOVP,PCOVD,&
     & PCOVQ,KLEV,KNUMB,YD_JB_STRUCT)  

!**** *SUEJBDAT* - Input data for the background constraint Jb for Aladin

!    Purpose. Read and prepare data for the error covariance model.
!    --------

!    Interface. CALL SUEJBDAT96
!    ----------

!    Implicit arguments : common YOMJG and related files.
!    --------------------

!    Explicit arguments : In : CDJBTYPE = type of setups
!    -------------------- In : KPRT = print level
!                         Out : PCOVx   = covariances for parameter x

!    Method.
!    -------
!    0. Initialize Jb type and general-purpose data.
!    1. Read data from Jbtype-dependent files.
!    2. Checks the geometry correspondance between model setup and files
!       (there is no interpolation!!!) - NOT YET DONE for STABAL96 !!!
!    3. Perform a set of Jbtype-dependent monkey business like :
!          Map covariances onto model spectral representation.
!          Correct (T,Ps) covariances for hydrostati!balance.
!    4. Convert (T,Ps) into P covariances, simultaneously computing
!       the P->(T,Ps) operator.

!    Externals: see below.
!    ----------
!                       v
!    Author : G. Gregoric, based on SUJBCOV and SUNSFCE
!    --------
!     97-06-16 Original

!    Modifications :
!    ---------------
!     02-03-26  M. Jerczynski: removal of LGSA
!     03-01-22  C. Fischer: implement LCORCOSU
!     M.Hamrud      01-Oct-2003 CY28 Cleaning
!     04-10-07  C.Soci: CY29 cleaning
!     09-sep_2008 B Chapnik introduces case where B stats truncature in file are =/= from working trunc. 
!     T. Montmerle: May 2011      oopsimization
!     B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     Y. Michel   28-10-2015 : Reading GSA files in ext. Merging spectral Bs.
!    ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM, JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMJG    , ONLY : JB_STRUCT, TYPE_JB_STRUCT
USE YOMCST   , ONLY : RPI
!    ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
TYPE(TYPE_JB_STRUCT), INTENT(IN) :: YD_JB_STRUCT
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
CHARACTER(LEN=10) ,INTENT(IN)    :: CDJBTYPE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPRT 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOVTPS(KLEV+1,KLEV+1,0:KNUMB-1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOVP(KLEV,KLEV,0:KNUMB-1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOVD(KLEV,KLEV,0:KNUMB-1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOVQ(KLEV,KLEV,0:KNUMB-1) 

!    ------------------------------------------------------------------

REAL(KIND=JPRB),ALLOCATABLE :: ZFCOVTPS(:,:,:) 
REAL(KIND=JPRB),ALLOCATABLE :: ZFCOVP(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZFCOVD(:,:,:)  
REAL(KIND=JPRB),ALLOCATABLE :: ZFCOVQ(:,:,:)

REAL(KIND=JPRB),ALLOCATABLE :: ZFCOVTPS_ENS(:,:,:) 
REAL(KIND=JPRB),ALLOCATABLE :: ZFCOVP_ENS(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZFCOVD_ENS(:,:,:)  
REAL(KIND=JPRB),ALLOCATABLE :: ZFCOVQ_ENS(:,:,:)

CHARACTER(LEN=25) :: CLFILE
INTEGER(KIND=JPIM) :: IFLEVG,IMSMAX,IISMAX,JI,JJ,ITRUNC,IMN

REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZTRUNC, ZALPHA

LOGICAL :: LLMERGECOV=.TRUE.

!    ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "suejbcosu.intfb.h"
#include "readjbdat96.intfb.h"
!    ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEJBDAT96',0,ZHOOK_HANDLE)

ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & NSMAX=>YDGEOMETRY%YRDIM%NSMAX)

!---------------------------------------------------------------------------
!  0. Describe initialization method

IF((KLEV /= NFLEVG).OR.(KNUMB-1 /= NSMAX))&
     & CALL ABOR1('BAD INTERFACE TO SUEJBDAT96')  
IFLEVG=KLEV

WRITE(NULOUT,*) 'SUEJBDAT: Jb data is initialized as follows:'
IF (CDJBTYPE=='STABAL96') THEN  !  only the 'STABAL96' option is implemented
   WRITE(NULOUT,*) ' covariances implied by statistical balance'
ELSE
   CALL ABOR1('Unknown Jb data config')
ENDIF

!---------------------------------------------------------------------------
!  1. Read GSA files for STABAL
!      (later we would like to introduce the domain parameters control)

CLFILE='stabal96.cv'
CALL READJBDAT96(YDGEOMETRY,YD_JB_STRUCT,CLFILE,IISMAX,IMSMAX,IFLEVG,&
     & ZFCOVTPS,ZFCOVP,ZFCOVD,ZFCOVQ)
WRITE(NULOUT,*) 'GEOMETRY OF ',CLFILE,' IS: ',IISMAX,IMSMAX,IFLEVG
ITRUNC=IISMAX

IF (IISMAX /= JB_STRUCT%CONFIG%NSMAX_JB) CALL ABOR1 ('NSMAX_JB not the same &
     &in stabal.bal and stabal.cv')
IF (IMSMAX /= JB_STRUCT%CONFIG%NMSMAX_JB) CALL ABOR1 ('NMSMAX_JB not the same &
     &in stabal.bal and stabal.cv')

!---------------------------------------------------------------------------
!  2. (No) vertical interpolation

WRITE(NULOUT,*) ' No vertical interpolation of covariances.'
IF (NFLEVG/=IFLEVG) CALL ABOR1(&
     & 'Vertical interpolation of Jb-STABAL is not implemented.')  

! P is vor, D is unbal div, TPS is unbal (T,Lnps), Q is unbal q.

!------------------------------------------------------------------------
!  3. Statistic truncation down to NSMAX

IMN=MIN(NSMAX,ITRUNC)
PCOVP(:,:,0:IMN)  =ZFCOVP(:,:,0:IMN)
PCOVD(:,:,0:IMN)  =ZFCOVD(:,:,0:IMN)
PCOVTPS(:,:,0:IMN)=ZFCOVTPS(:,:,0:IMN)
PCOVQ(:,:,0:IMN)  =ZFCOVQ(:,:,0:IMN)

!------------------------------------------------------------------------
!  4. Hybrid covariances if required (e.g. file stabal96_ens.cv provided)

CLFILE='stabal96_ens.cv'
INQUIRE(FILE=TRIM(CLFILE),EXIST=LLMERGECOV)
IF (LLMERGECOV) THEN
   WRITE(NULOUT,*)'SUEJBDAT96:: merge covariance matrices with the ensemble one'
   ! read ensemble file, with lower truncation
   CALL READJBDAT96(YDGEOMETRY,YD_JB_STRUCT,CLFILE,IISMAX,IMSMAX,IFLEVG,&
        & ZFCOVTPS_ENS,ZFCOVP_ENS,ZFCOVD_ENS,ZFCOVQ_ENS)
   WRITE(NULOUT,*) 'GEOMETRY OF ',CLFILE,' IS: ',IISMAX,IMSMAX,IFLEVG
   ! hybrid covs
   ITRUNC=MIN(NSMAX,IISMAX)
   ZTRUNC=REAL(ITRUNC,JPRB)
   DO JI=0,ITRUNC
      ZALPHA=COS(0.5_JPRB*RPI*MIN(REAL(JI,JPRB),ZTRUNC)/ZTRUNC)**2
      WRITE(NULOUT,*)' SUEJBDAT96: ITRUNC=',JI,' ZALPHA=',ZALPHA
      PCOVP(:,:,JI)=(1.0_JPRB-ZALPHA)*ZFCOVP(:,:,JI)+ZALPHA*ZFCOVP_ENS(:,:,JI)
      PCOVD(:,:,JI)=(1.0_JPRB-ZALPHA)*ZFCOVD(:,:,JI)+ZALPHA*ZFCOVD_ENS(:,:,JI)
      PCOVQ(:,:,JI)=(1.0_JPRB-ZALPHA)*ZFCOVQ(:,:,JI)+ZALPHA*ZFCOVQ_ENS(:,:,JI)
      PCOVTPS(:,:,JI)=(1.0_JPRB-ZALPHA)*ZFCOVTPS(:,:,JI)+ZALPHA*ZFCOVTPS_ENS(:,:,JI)
   ENDDO
   ! deallocate
   IF (ALLOCATED(ZFCOVTPS_ENS)) DEALLOCATE(ZFCOVTPS_ENS)
   IF (ALLOCATED(ZFCOVD_ENS)) DEALLOCATE(ZFCOVD_ENS)
   IF (ALLOCATED(ZFCOVQ_ENS)) DEALLOCATE(ZFCOVQ_ENS)
   IF (ALLOCATED(ZFCOVP_ENS)) DEALLOCATE(ZFCOVP_ENS)
ENDIF

!  Security : force dummy covariances for vor/div at n=0
PCOVP(:,:,0)=0.0_JPRB
PCOVD(:,:,0)=0.0_JPRB
DO JJ=1,NFLEVG
   PCOVP(JJ,JJ,0)=1.0_JPRB
   PCOVD(JJ,JJ,0)=1.0_JPRB
ENDDO

! here - for Arpege - they reset q correlations above 100hPa to 0 
! nothing done for ALADIN ? (ms)

!------------------------------------------------------------------------
!  5.  Make covariance matrices compactly supported

IF (JB_STRUCT%CONFIG%LCORCOSU) THEN
   IF((CDJBTYPE=='STABAL96').OR.(CDJBTYPE=='TOTENRGY')) THEN
      CALL SUEJBCOSU(YDGEOMETRY,JB_STRUCT%CONFIG%NJBVERB,PCOVTPS,PCOVP,PCOVD,PCOVQ,&
           & SIZE(PCOVP,1),SIZE(PCOVP,3))  
   ENDIF
ENDIF

IF (ALLOCATED(ZFCOVTPS)) DEALLOCATE(ZFCOVTPS)
IF (ALLOCATED(ZFCOVD)) DEALLOCATE(ZFCOVD)
IF (ALLOCATED(ZFCOVQ)) DEALLOCATE(ZFCOVQ)
IF (ALLOCATED(ZFCOVP)) DEALLOCATE(ZFCOVP)

!    ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEJBDAT96',1,ZHOOK_HANDLE)
END SUBROUTINE SUEJBDAT96
