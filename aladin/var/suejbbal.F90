SUBROUTINE SUEJBBAL(YDGEOMETRY,CDJBTYPE,YD_JB_STRUCT)

!**** *SUEJBBAL* - Prepare balance specifications for background constraint Jb

!     Purpose. Prepare the error covariance model.
!     --------

!     Interface. CALL SUEJBBAL
!     ----------

!     Explicit arguments : In : CDJBTYPE = config string for Jb
!     -------------------- 

!     Implicit arguments : common YOMJG and related files.
!     --------------------

!     Method.
!     -------

!     Externals: see below.
!     ----------

!     Author : Andras Horanyi *CNRM/GMAP/EXT*
!     --------
!      97-11-21 ORIGINAL

!     Modifications :
!     ---------------
!      02-03-26 M. Jerczynski : removal of LGSA
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R.El Ouaraini 18-Feb-2004 Beta-plane balance for Aladin
!      C.Soci        07-Oct-2004 CY29 cleaning 
!      B.Chapnik     20-aug-2008 truncate statistics for minim in reduced space.
!      K. Yessad (Aug 2009): cleaning
!      A. Bogatchev (Sep 2010) : cleaning KPRT
!      T. Montmerle (May 2011) : oopsimization
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      Y. Michel   28-10-2015 : Reading GSA files in ext. Merging spectral Bs.
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMJG, ONLY : TYPE_JB_STRUCT
USE YOMLUN   ,ONLY : NULOUT
USE YOMCST   ,ONLY : RPI
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
CHARACTER(LEN=10) ,INTENT(IN)    :: CDJBTYPE 
TYPE(TYPE_JB_STRUCT), INTENT(INOUT) :: YD_JB_STRUCT

!     ------------------------------------------------------------------

REAL(KIND=JPRB),ALLOCATABLE :: ZSTPS(:,:,:),ZSDIV(:,:,:),ZSHUM(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZBFACT(:),ZIBFACT(:)

INTEGER(KIND=JPIM),ALLOCATABLE :: ISIDOR1(:),ISIDOR2(:),ISOREL1(:),ISOREL2(:) 


INTEGER(KIND=JPIM) :: IFLEV,IMSMAX,IISMAX,ITRUNC,ISPEC2
INTEGER(KIND=JPIM) :: JMLOC,IM,JN,INMLOC,INMG,JI
INTEGER(KIND=JPIM) :: ICONT1,ICONT2,ISTOP1,ISTOP2,III

REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZTRUNC, ZALPHA

CHARACTER(LEN=25) :: CLFILE

LOGICAL :: LLMERGECOV=.FALSE.

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "readjbbal.intfb.h"
#include "suejbbalbeta.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEJBBAL',0,ZHOOK_HANDLE)

ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & YRLEP=>YDGEOMETRY%YRELAP, &
 & NUMP=>YDGEOMETRY%YRDIM%NUMP, NSMAX=>YDGEOMETRY%YRDIM%NSMAX, NMSMAX=>YDGEOMETRY%YRDIM%NMSMAX, NSPEC2G=>YDGEOMETRY%YRDIM%NSPEC2G)

!     -----------------------------------------------------------------
!        0. Preliminary printouts

WRITE(NULOUT,*) 'SUEJBBAL: Jb balance, config=',CDJBTYPE
IF(CDJBTYPE=='STABAL96') THEN
  WRITE(NULOUT,*) ' Statistical linear balance (BALSTAT)'
ELSE
  CALL ABOR1('Unknown Jb balance config')
ENDIF

!     -----------------------------------------------------------------
!  1. Read stabal file -> external routine readjbbal

WRITE(NULOUT,*) 'Read data for statistical balance operator'
CLFILE='stabal96.bal'
CALL READJBBAL(YDGEOMETRY,CLFILE,IISMAX,IMSMAX,IFLEV,ZBFACT,ZSDIV,ZSTPS,ZSHUM)

!! lets us initialize some variables and allocate a few arrays
YD_JB_STRUCT%CONFIG%NSMAX_JB=IISMAX
YD_JB_STRUCT%CONFIG%NMSMAX_JB=IMSMAX
ITRUNC=IISMAX

!     -----------------------------------------------------------------
!   2.   Fill relevant arrays in JB_STRUCT

!  2.1 Tests on model geometry
IF (IFLEV/=NFLEVG)CALL ABOR1(' Vertical balance interpol not implemented')
IF (NSMAX>ITRUNC) CALL ABOR1(' Stat balance is only up to NSMAX')
IF (NSMAX<ITRUNC) WRITE(NULOUT,*) 'Truncating balance'

!  2.2 Convert into model geometry
YD_JB_STRUCT%JB_DATA%SDIV(:,:,:)=ZSDIV(:,:,0:NSMAX)
YD_JB_STRUCT%JB_DATA%STPS(:,:,:)=ZSTPS(:,:,0:NSMAX)
YD_JB_STRUCT%JB_DATA%SHUM(:,:,:)=ZSHUM(:,:,0:NSMAX)


!  2.3 Distribute ZBFACT
!!number of coefficients in the ellipse for
!!IISMAX,IMSMAX. We also get info. about the ellipse (NSMAX, NMSMAX)
!!since it will be needed later (to truncate PBFACT).
ALLOCATE(ISOREL1(0:NSMAX))
ALLOCATE(ISIDOR1(0:NMSMAX))
ALLOCATE(ISOREL2(0:IISMAX))
ALLOCATE(ISIDOR2(0:IMSMAX))
ISOREL1(:)=0
ISOREL2(:)=0
ISIDOR1(:)=0
ISIDOR2(:)=0
CALL ELLIPS(NSMAX,NMSMAX,ISIDOR1,ISOREL1)  !! small trunc
CALL ELLIPS(IISMAX,IMSMAX,ISIDOR2,ISOREL2) !! large trunc
ISPEC2=0
DO III=0,IMSMAX
   ISPEC2=ISPEC2+4*(ISIDOR2(III)+1)
ENDDO

!  distribute zbfact among procs in state vector-type
!  because bfact is of size nspec2
ALLOCATE(ZIBFACT(NSPEC2G)) !!BC
!! first fill zibfact with zbfact coeficients truncated

ICONT1=1
ICONT2=1
!!now copying components of ZBFACT vector (with dim NSPEC2 corresponding to the large trunc NSMAX_JB) into
!!ZIBFACT (smaller array with dim nspec2 correspondin to nsmax<=nsmax_jb) 
DO III=0,NMSMAX
   ISTOP1=4*(ISIDOR1(III)+1)
   ISTOP2=4*(ISIDOR2(III)+1)
!!write(nulout,*)'merid nB0 ', III, 'Rank of coef. in trunc. array', ICONT1,':',ICONT1+ISTOP1-1,&
!! &'Rang of coef. in full array ',ICONT2,':',ICONT2+ISTOP1-1
   ZIBFACT(ICONT1:ICONT1+ISTOP1-1)=ZBFACT(ICONT2:ICONT2+ISTOP1-1)
   ICONT1=ICONT1+ISTOP1
   ICONT2=ICONT2+ISTOP2
ENDDO

! Fill JB_STRUCT with BFACT
DO JMLOC = 1, NUMP
   IM=YDGEOMETRY%YRLAP%MYMS(JMLOC)
   DO JN = 0, YRLEP%NCPL4M(IM)-1
      INMLOC = YRLEP%NESM0(IM)+JN
      INMG = YRLEP%NESM0G(IM)+JN
      YD_JB_STRUCT%JB_DATA%BFACT(INMLOC) = ZIBFACT(INMG)
   ENDDO
ENDDO

!  2.4 Setup beta-plane balance
IF (YD_JB_STRUCT%CONFIG%LJBBALBETA) THEN
   CALL SUEJBBALBETA(YDGEOMETRY,YDGEOMETRY%YRLAP%MYMS,YRLEP%NCPL4M,YRLEP%NESM0)
ENDIF

!  2.5 Deallocate (allocation done in readjbbal for ZSXXX)
IF (ALLOCATED(ZSTPS)) DEALLOCATE(ZSTPS)
IF (ALLOCATED(ZSDIV)) DEALLOCATE(ZSDIV)
IF (ALLOCATED(ZSHUM)) DEALLOCATE(ZSHUM)
IF (ALLOCATED(ZBFACT)) DEALLOCATE(ZBFACT)
IF (ALLOCATED(ZIBFACT)) DEALLOCATE(ZIBFACT)
IF (ALLOCATED(ISOREL1)) DEALLOCATE(ISOREL1)
IF (ALLOCATED(ISIDOR1)) DEALLOCATE(ISIDOR1)
IF (ALLOCATED(ISOREL2)) DEALLOCATE(ISOREL2)
IF (ALLOCATED(ISIDOR2)) DEALLOCATE(ISIDOR2)

!     -----------------------------------------------------------------
!   3.   Optionnally, merge covariance matrices with the ensemble one

CLFILE='stabal96_ens.bal'
INQUIRE(FILE=TRIM(CLFILE),EXIST=LLMERGECOV)
IF (LLMERGECOV) THEN   
   WRITE(NULOUT,*) 'SUEJBBAL:: merge covariance matrices with the ensemble one'

   ! 3.1 read ensemble file, with lower truncation
   CALL READJBBAL(YDGEOMETRY,CLFILE,IISMAX,IMSMAX,IFLEV,ZBFACT,ZSDIV,ZSTPS,ZSHUM)
   
   ! 3.2 Tests on model geometry
   IF (IFLEV/=NFLEVG) CALL ABOR1(' Vertical balance interpol not implemented')
   ITRUNC=MIN(NSMAX,IISMAX)

   ! 3.4 hybrid covs (not done for zbfact yet)
   ZTRUNC=REAL(ITRUNC,JPRB)
   DO JI=0,ITRUNC
      ZALPHA=COS(0.5_JPRB*RPI*MIN(REAL(JI,JPRB),ZTRUNC)/ZTRUNC)**2
      WRITE(NULOUT,*)' SUEJBBAL: ITRUNC=',JI,' ZALPHA=',ZALPHA
      YD_JB_STRUCT%JB_DATA%SDIV(:,:,JI)=(1.0_JPRB-ZALPHA)*YD_JB_STRUCT%JB_DATA%SDIV(:,:,JI)+ZALPHA*ZSDIV(:,:,JI)
      YD_JB_STRUCT%JB_DATA%STPS(:,:,JI)=(1.0_JPRB-ZALPHA)*YD_JB_STRUCT%JB_DATA%STPS(:,:,JI)+ZALPHA*ZSTPS(:,:,JI)
      YD_JB_STRUCT%JB_DATA%SHUM(:,:,JI)=(1.0_JPRB-ZALPHA)*YD_JB_STRUCT%JB_DATA%SHUM(:,:,JI)+ZALPHA*ZSHUM(:,:,JI)
   ENDDO

   ! 3.5 deallocate (allocation done in readjbbal)
   IF (ALLOCATED(ZSTPS)) DEALLOCATE(ZSTPS)
   IF (ALLOCATED(ZSDIV)) DEALLOCATE(ZSDIV)
   IF (ALLOCATED(ZSHUM)) DEALLOCATE(ZSHUM)
   IF (ALLOCATED(ZBFACT)) DEALLOCATE(ZBFACT)
ENDIF
!     ------------------------------------------------------------------
END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('SUEJBBAL',1,ZHOOK_HANDLE)
END SUBROUTINE SUEJBBAL
