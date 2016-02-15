SUBROUTINE SUEJKNORM(YDDIMV,YD_JB_STRUCT)

!**** *SUEJKNORM* - Input covariances for the large scale 
!                   constraint Jk for Aladin

!    Purpose. Read and prepare data for the error covariance model.
!    --------

!    Interface. CALL SUEJKNORM
!    ----------

!    Implicit arguments : 
!    --------------------

!    Explicit arguments : 
!    -------------------- 

!    Method.
!    -------

!    Externals: see below.
!    ----------

!    Author : 
!    --------
!    Vincent Guidard & Claude Fischer  *CNRM/GMAP*

!    Modifications :
!    ---------------
!       Original :    01-Apr-2004
!       K. Yessad (Jan 2010): remove useless variables.
!       B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!       O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!    ------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,RESERVE_LUN, FREE_LUN
USE YOMMP0   , ONLY : NPROC    ,MYPROC

USE YEMJK    , ONLY : FJKNORM2 ,FJKNORM3,NSMAXJK
USE YOMJG    , ONLY : TYPE_JB_STRUCT

!    ------------------------------------------------------------------

IMPLICIT NONE

!  file-specific data
TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
TYPE(TYPE_JB_STRUCT), INTENT(IN) :: YD_JB_STRUCT
REAL(KIND=JPRB) :: ZPDAT(YDDIMV%NFLEVG+1)
REAL(KIND=JPRB),ALLOCATABLE :: ZFCOVTPS(:,:,:) , ZFCOVQ(:,:,:),&
 & ZFCOVP  (:,:,:) , ZFCOVD(:,:,:)  
REAL(KIND=JPRB) :: ZDUM(YDDIMV%NFLEVG,YDDIMV%NFLEVG,0:NSMAXJK)

!  GSA file-specific data
CHARACTER :: CLID*10,CLCOM*70

INTEGER(KIND=JPIM) :: ICHKWD, IDATE, IDIM1, IDIM2, ILENDEF,&
 & INBMAT, INBSET, IORIG, IPAR1, IPAR2, ISETDIST,&
 & ITIME, ITRUNC, ITYPDI1, ITYPDI2, ITYPMAT,&
 & IWEIGHT, JJ, JK, JN, IOMASTER, IULTMP

REAL(KIND=JPRB) :: ZDUMMY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "commjbdat.intfb.h"

!    -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEJKNORM',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL)
!    -----------------------------------------------------------------

!  1. Read raw data

ZPDAT(:) = -999.0_JPRB

!  1.0 Allocate raw data arrays

IOMASTER=1

ITRUNC=NSMAXJK
ALLOCATE(ZFCOVTPS(NFLEVG+1,NFLEVG+1,0:ITRUNC))
ALLOCATE(ZFCOVQ(NFLEVG,NFLEVG,0:ITRUNC))
ALLOCATE(ZFCOVD (NFLEVG,NFLEVG,0:ITRUNC))
ALLOCATE(ZFCOVP (NFLEVG,NFLEVG,0:ITRUNC))
WRITE(NULOUT,*) ' expected data truncation=',ITRUNC

!  1.1 Read GSA files for NONSEP

IF (MYPROC==IOMASTER) THEN
  WRITE(NULOUT,*) ' Reading NONSEP93 GSA covariances for Jk'
!           GSA file header
  IULTMP = RESERVE_LUN()
  OPEN(IULTMP,FILE='nonsep93_jk.cvt',FORM='UNFORMATTED')
  READ(IULTMP) CLID
  WRITE(NULOUT,*) 'GSA ID=',CLID
  IF (CLID /= 'NONSEP93') CALL ABOR1('Bad ID in GSA file')
  READ(IULTMP) CLCOM
  WRITE(NULOUT,*) ' Description : ',CLCOM
  READ(IULTMP) IORIG,IDATE,ITIME,INBSET
  WRITE(NULOUT,*) ' Center=',IORIG,' Date=',IDATE,' Time=',ITIME
  CALL FLUSH(NULOUT)

!           GSA set 1 : reading cov Tps
  READ(IULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
  READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
  IF ((IDIM1/=IDIM2).OR.(IPAR1/=IPAR2)&
     & .OR.(ITYPDI1/=ITYPDI2)) CALL ABOR1('Nonsymmetric matrix')  
  WRITE(NULOUT,*) ' Matrix dimension=',IDIM1
  IF(IDIM1<=0) CALL ABOR1(' Bad matrix dimensions')
  READ(IULTMP)
  READ(IULTMP)
  IF(ITYPDI1/=1) CALL ABOR1('Matrix not on pressure levels')
  IF(IPAR1/=2) CALL ABOR1('Not Tps in GSA set 1')
  DO JN=0,ITRUNC
    READ(IULTMP) ZDUMMY
    READ(IULTMP) ((ZFCOVTPS(JJ,JK,JN),JJ=1,NFLEVG+1),JK=1,NFLEVG+1),ICHKWD
    IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word 1')
  ENDDO
  CALL FLUSH(NULOUT)

!           GSA set 2 : reading cov q
  READ(IULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
  READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
  IF ((IDIM1/=IDIM2).OR.(IPAR1/=IPAR2)&
     & .OR.(ITYPDI1/=ITYPDI2)) CALL ABOR1('Nonsymmetric matrix')  
  WRITE(NULOUT,*) ' Matrix dimension=',IDIM1
  IF(IDIM1<=0) CALL ABOR1(' Bad matrix dimensions')
  READ(IULTMP)
  READ(IULTMP)
  IF(ITYPDI1/=1) CALL ABOR1('Matrix not on pressure levels')
  IF(IPAR1/=3) CALL ABOR1('Not q in GSA set 1')
  DO JN=0,ITRUNC
    READ(IULTMP) ZDUMMY
    READ(IULTMP) ((ZFCOVQ(JJ,JK,JN),JJ=1,NFLEVG),JK=1,NFLEVG),ICHKWD
    IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word 1')
  ENDDO
  CALL FLUSH(NULOUT)
!           GSA set 3 : reading cov vor
  READ(IULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
  READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
  IF ((IDIM1/=IDIM2).OR.(IPAR1/=IPAR2)&
     & .OR.(ITYPDI1/=ITYPDI2)) CALL ABOR1('Nonsymmetric matrix')  
  WRITE(NULOUT,*) ' Matrix dimension=',IDIM1
  IF(IDIM1<=0) CALL ABOR1(' Bad matrix dimensions')
  READ(IULTMP)
  READ(IULTMP)
  IF(ITYPDI1/=1) CALL ABOR1('Matrix not on pressure levels')
  IF(IPAR1/=4) CALL ABOR1('Not vorticity in GSA set 1')
  DO JN=0,ITRUNC
    READ(IULTMP) ZDUMMY
    READ(IULTMP) ((ZFCOVP(JJ,JK,JN),JJ=1,NFLEVG),JK=1,NFLEVG),ICHKWD
    IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word 1')
  ENDDO
  CALL FLUSH(NULOUT)

!           GSA set 4 : reading cov div
  READ(IULTMP) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
  READ(IULTMP) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2
  IF ((IDIM1/=IDIM2).OR.(IPAR1/=IPAR2)&
     & .OR.(ITYPDI1/=ITYPDI2)) CALL ABOR1('Nonsymmetric matrix')  
  WRITE(NULOUT,*) ' Matrix dimension=',IDIM1
  IF(IDIM1<=0) CALL ABOR1(' Bad matrix dimensions')
  READ(IULTMP)
  READ(IULTMP)
  IF(ITYPDI1/=1) CALL ABOR1('Matrix not on pressure levels')
  IF(IPAR1/=5) CALL ABOR1('Not divergence in GSA set 1')
  DO JN=0,ITRUNC
    READ(IULTMP) ZDUMMY
    READ(IULTMP) ((ZFCOVD(JJ,JK,JN),JJ=1,NFLEVG),JK=1,NFLEVG),ICHKWD
    IF(ICHKWD /= 3141592) CALL ABOR1('Bad GSA control word 1')
  ENDDO
  CALL FLUSH(NULOUT)
  CLOSE(IULTMP)
  CALL FREE_LUN(IULTMP)
ENDIF
IF (NPROC > 1) THEN
  CALL COMMJBDAT('STABAL96  ',NFLEVG,ITRUNC,ZPDAT,&
   & ZFCOVTPS,ZFCOVQ,ZFCOVD,ZFCOVP,ZDUM,YD_JB_STRUCT)
ENDIF

!    2.0 Initialize JKNORM*
FJKNORM3(:,:,:) = 0.0_JPRB
FJKNORM2(:,:)   = 0.0_JPRB
DO JN = 0,ITRUNC
  DO JK = 1, NFLEVL
    FJKNORM3(JK,JN,1) = 1.0_JPRB/ZFCOVP(JK,JK,JN)
    FJKNORM3(JK,JN,2) = 1.0_JPRB/ZFCOVD(JK,JK,JN)
    FJKNORM3(JK,JN,3) = 1.0_JPRB/ZFCOVTPS(JK,JK,JN)
    FJKNORM3(JK,JN,4) = 1.0_JPRB/ZFCOVQ(JK,JK,JN)
  ENDDO
  FJKNORM2(JN,1) = 1/ZFCOVTPS(NFLEVL+1,NFLEVL+1,JN)
ENDDO
WRITE(NULOUT,*) 'MYPROC, ZPDAT=',MYPROC,ZPDAT
CALL FLUSH(NULOUT)

IF (ALLOCATED(ZFCOVTPS)) DEALLOCATE(ZFCOVTPS)
IF (ALLOCATED(ZFCOVD)) DEALLOCATE(ZFCOVD)
IF (ALLOCATED(ZFCOVQ)) DEALLOCATE(ZFCOVQ)
IF (ALLOCATED(ZFCOVP)) DEALLOCATE(ZFCOVP)

!    -----------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEJKNORM',1,ZHOOK_HANDLE)
END SUBROUTINE SUEJKNORM
