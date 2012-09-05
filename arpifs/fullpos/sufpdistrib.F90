SUBROUTINE SUFPDISTRIB

!**** *SUFPDISTRIB*  - Setup Fullpos distribution and slicing

!     PURPOSE.
!     --------

!       To initialize the post-processing horizontal distribution in the
!       departure and the arrival geometries.
!       To initialize the array slicing for vector or memory cache optimization.

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPDISTRIB*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE.

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL :  24-Jul-2012 from SUBFPOS

!     MODIFICATIONS.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM ,   JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LELAM
USE YOMFPC   , ONLY : NFPDOM   ,LTRACEFP
USE YOMFPD   , ONLY : NFPSIZEG
USE YOMFPG   , ONLY : NFPRGPG  ,LFPOSHOR ,LFPEZO   ,LFPOSBUF ,NFPDISTRIB
USE YOMFPEZO , ONLY : NSTREFP  ,NFPROMEL ,NFPEL    ,NFPEX    ,NFPEG    ,NFPEBLKS
USE YOMFPSC2 , ONLY : NFPBLOCS ,NFPROMA  ,NFPSTART ,NFPEND   ,NFPSORT  , &
 & NFPBLOFF ,NFPBLOCS_DEP,NFPROMA_DEP,NFPSTART_DEP,NFPEND_DEP,NFPSORT_DEP, &
 & NFPBLOFF_DEP

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=39) :: CLFMT='(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)'
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "sufpg2.intfb.h"
#include "suefpg3.intfb.h"
#include "sufpezo.intfb.h"
#include "sumpfpos.intfb.h"
#include "sumpfpos_dep.intfb.h"
#include "sufpsc2_dep.intfb.h"
#include "sufpsc2.intfb.h"

!     ------------------------------------------------------------------
!     ZFPxxx : fields computed on the global output grid(s)

REAL(KIND=JPRB) :: ZFPLA(NFPRGPG), ZFPLO(NFPRGPG)
REAL(KIND=JPRB) :: ZFPGM(NFPRGPG), ZFPNORX(NFPRGPG), ZFPNORY(NFPRGPG)
INTEGER(KIND=JPIM) :: IFPNUMD(NFPRGPG)
INTEGER(KIND=JPIM) :: IPTR, JDOM
LOGICAL :: LLAMBUF

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUFPDISTRIB',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

!*       1. GLOBAL COORDINATES, MAP FACTOR, RELATIVE COMPASS & DOMAIN INDEX
!           ---------------------------------------------------------------

!*       1.1 Computation of coordinates, map factor & relative compass

CALL SUFPG2(NFPRGPG,LFPOSHOR,ZFPLA,ZFPLO,ZFPGM,ZFPNORX,ZFPNORY)
IF(LTRACEFP) THEN
  WRITE(NULOUT,'('' SUFPG2 FOUND OUT : LFPOSHOR = '',L2)') LFPOSHOR
ENDIF

!*       1.2 Control that the points are inside the model domain

IF (LELAM.AND.LFPOSHOR) THEN
  CALL SUEFPG3(NFPRGPG,ZFPLA,ZFPLO)
ENDIF

!*       1.3 Subdomain index

IPTR=0
DO JDOM=1,NFPDOM
  IFPNUMD(IPTR+1:IPTR+NFPSIZEG(JDOM))=JDOM
  IPTR=IPTR+NFPSIZEG(JDOM)
ENDDO

!*       2. EXTENSION ZONE : SETUP & DISTRIBUTION
!           -------------------------------------

LLAMBUF=LELAM.AND..NOT.LFPOSBUF
IF (LFPEZO.OR.LLAMBUF) THEN
  CALL SUFPEZO(LLAMBUF,ZFPGM,ZFPNORX,ZFPNORY)
ELSE
  NSTREFP=1
  NFPROMEL=0
  NFPEL=0
  NFPEX=0
  NFPEG=0
  NFPEBLKS=0
ENDIF

!*       3. CORE : DISTRIBUTION
!           -------------------

CALL SUMPFPOS_DEP(LFPOSBUF,ZFPLA,ZFPLO,ZFPGM,IFPNUMD)
CALL SUMPFPOS(LFPOSBUF,ZFPLA,ZFPLO,ZFPGM,ZFPNORX,ZFPNORY)

!*       4. INITIALIZE NFPROMA SLICING
!           --------------------------

CALL SUFPSC2_DEP

IF (NFPDISTRIB>0) THEN

  CALL SUFPSC2

ELSE

  NFPROMA=NFPROMA_DEP
  NFPBLOCS=NFPBLOCS_DEP

  IF (ALLOCATED(NFPSTART)) DEALLOCATE(NFPSTART)
  ALLOCATE(NFPSTART(NFPBLOCS))
  IF (ALLOCATED(NFPEND)) DEALLOCATE(NFPEND)
  ALLOCATE(NFPEND(NFPBLOCS))
  IF (ALLOCATED(NFPBLOFF)) DEALLOCATE(NFPBLOFF)
  ALLOCATE(NFPBLOFF(NFPBLOCS))
  IF (LTRACEFP) THEN
    WRITE(NULOUT,CLFMT) 'NFPSTART ',SIZE(NFPSTART),SHAPE(NFPSTART)
    WRITE(NULOUT,CLFMT) 'NFPEND   ',SIZE(NFPEND),SHAPE(NFPEND)
    WRITE(NULOUT,CLFMT) 'NFPBLOFF ',SIZE(NFPBLOFF),SHAPE(NFPBLOFF)
  ENDIF
  IF (ALLOCATED(NFPSORT)) DEALLOCATE(NFPSORT)
  ALLOCATE(NFPSORT(NFPROMA,NFPBLOCS))
  IF (LTRACEFP) WRITE(NULOUT,CLFMT) 'NFPSORT   ',SIZE(NFPSORT),SHAPE(NFPSORT)

  NFPSTART(:)=NFPSTART_DEP(:)
  NFPEND(:)=NFPEND_DEP(:)
  NFPSORT(:,:)=NFPSORT_DEP(:,:)
  NFPBLOFF(:)=NFPBLOFF_DEP(:)

  WRITE(NULOUT,'(A)') ' SUFPDISTRIB: case NFPDISTRIB=0 '
  WRITE(NULOUT,'(A)') ' NFPROMA=NFPROMA_DEP; NFPBLOCS=NFPBLOCS_DEP '
  WRITE(NULOUT,'(A)') ' NFPSTART=NFPSTART_DEP; NFPEND=NFPEND_DEP '
  WRITE(NULOUT,'(A)') ' NFPSORT=NFPSORT_DEP; NFPBLOFF=NFPBLOFF_DEP '

ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUFPDISTRIB',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPDISTRIB
