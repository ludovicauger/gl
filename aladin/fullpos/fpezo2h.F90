SUBROUTINE FPEZO2H(YDQTYPE,KFLD,KCOD,LDBIP,YDCLIMO,PWSXI,PWDXI,YDNAMFPSCI,YDAFN,KFPXFLD,YDFPGEO,YDEPHY,YDML_PHY_MF,YDFPUSERGEO,CDCONF, &
 & LDFPOSHOR,PDATA,YDAUX)

!**** *FPEZO2H: Post-processing of extension zone -spline method

!     Purpose.
!     --------

!          Control subroutine for post-processing of extension zone :
!          Fill a buffer with fields to biperiodicise
!          then biperiodicise, then finally apply a correction to control
!          the non-physical overshoots of biperiodicisation.
!          The whole computation is performed over C+I+E but over C+I it is (it
!          must !) be neutral

!**   Interface.
!     ----------
!        *CALL* *FPEZO2H(CDCONF)*

!     Explicit arguments :
!     --------------------
!        LDBIP        : .T. if biperiodicisation must be performed
!        KFPXFLD : maximum number of fields to extract at a time
!        CDCONF - Configuration of work :
!                 'B' : dynamic fields (gp and fitted) in a single array
!                 'G' : auxilary surface fields
!                 'P' : surface fields
!        LDFPOSHOR : .TRUE. if actual horizontal interpolations (!?)
!        PDATA : input/output data array

!     Implicit arguments :  See modules above
!     --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      FPEZONE, PREFPBIPOS, POSFPBIPOS, SUEFPBIP.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      G. Radnoti
!      Original : 98-09-29

!     Modifications.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      D. Degrauwe : 02-2012 Boyd Biperiodization
!      R. El Khatib 31-Aug-2012 new E-zone management
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!      R. El Khatib 06-Sept-2013 Modularization
!      R. El Khatib 27-Sep-2013 Flexible location of biperiodicization
!      R. El Khatib 09-Aug-2016 Cleaning of biperiodicization management
!     ------------------------------------------------------------------

USE MODEL_PHYSICS_MF_MOD , ONLY : MODEL_PHYSICS_MF_TYPE
USE YOEPHY   , ONLY : TEPHY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMFPGEO , ONLY : TFPGEO
USE TYPE_FPUSERGEO, ONLY : TFPUSERGEO
USE YOMAFN        , ONLY : TAFN
USE YOMFPC        , ONLY : TNAMFPSCI
USE TYPE_FPOSBUF  , ONLY : FPOSBUF
USE TYPE_FPRQDYNS, ONLY : TYPE_FPRQDYN

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE (TYPE_FPRQDYN),  INTENT(IN) :: YDQTYPE
INTEGER(KIND=JPIM), INTENT(IN) :: KFLD
INTEGER(KIND=JPIM), INTENT(IN) :: KCOD(KFLD)              ! .T. if biperiodicisation must be performed
LOGICAL           , INTENT(IN) :: LDBIP(KFLD)              ! .T. if biperiodicisation must be performed
TYPE(FPOSBUF)     , INTENT(IN) :: YDCLIMO
REAL(KIND=JPRB)   , INTENT(IN) :: PWSXI
REAL(KIND=JPRB)   , INTENT(IN) :: PWDXI
TYPE(TNAMFPSCI)   , INTENT(IN) :: YDNAMFPSCI
TYPE(TAFN)        , INTENT(IN) :: YDAFN
INTEGER(KIND=JPIM), INTENT(IN) :: KFPXFLD
TYPE(TFPGEO)      , INTENT(IN) :: YDFPGEO
TYPE(TEPHY)       , INTENT(IN)  :: YDEPHY
TYPE(MODEL_PHYSICS_MF_TYPE),INTENT(IN):: YDML_PHY_MF
TYPE(TFPUSERGEO)  , INTENT(IN) :: YDFPUSERGEO(:)
CHARACTER(LEN=1)  , INTENT(IN) :: CDCONF 
LOGICAL           , INTENT(IN) :: LDFPOSHOR
REAL(KIND=JPRB)   , INTENT(INOUT) :: PDATA(YDFPGEO%NFPROMA,KFLD,YDFPGEO%NFPBLOCS)
TYPE(FPOSBUF)     , INTENT(IN), OPTIONAL :: YDAUX

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZBUF(YDFPGEO%NFPROMA,KFLD,YDFPGEO%NFPBLOCS) ! biperiodicisation buffers

INTEGER(KIND=JPIM) :: JBLOC                   ! Working block index
INTEGER(KIND=JPIM) :: IST, IEND
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "posfpbipos.intfb.h"
#include "prefpbipos.intfb.h"
#include "fpezone.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPEZO2H',0,ZHOOK_HANDLE)
ASSOCIATE(NFPEND=>YDFPGEO%NFPEND, NFPROMA=>YDFPGEO%NFPROMA, NFPBLOCS=>YDFPGEO%NFPBLOCS, NFPCLI=>YDNAMFPSCI%NFPCLI)
!     ------------------------------------------------------------------

WRITE(NULOUT,'('' FPEZO2H('',A1,'')'')') CDCONF
IST=1
DO JBLOC=1,NFPBLOCS
  IEND=NFPEND(JBLOC)
  CALL PREFPBIPOS(YDCLIMO,PWSXI,PWDXI,YDNAMFPSCI,YDAFN,YDML_PHY_MF,JBLOC,IST,IEND,NFPROMA,LDFPOSHOR,KFLD,KCOD,CDCONF, &
   & PDATA(:,:,JBLOC),ZBUF(:,:,JBLOC),YDAUX)
ENDDO
CALL FPEZONE(KFPXFLD,YDFPGEO,YDFPUSERGEO,LDBIP,KFLD,ZBUF)
DO JBLOC=1,NFPBLOCS
  IEND=NFPEND(JBLOC)
  CALL POSFPBIPOS(YDQTYPE,YDCLIMO,PWSXI,PWDXI,YDNAMFPSCI,YDAFN,YDEPHY,YDML_PHY_MF%YRPHY,YDML_PHY_MF%YRPHY1,IST,IEND,NFPROMA,LDFPOSHOR, &
   & JBLOC,KFLD,KCOD,CDCONF,ZBUF(:,:,JBLOC),PDATA(:,:,JBLOC),YDAUX)
ENDDO

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('FPEZO2H',1,ZHOOK_HANDLE)
END SUBROUTINE FPEZO2H
