SUBROUTINE DYNFPOS(YDGEOMETRY,YDFIELDS)

!**** *DYNFPOS*  - Full Post-Processing of dynamics

!     PURPOSE.
!     --------
!        Performs vertical then horizontal post-processing on dynamical fields

!**   INTERFACE.
!     ----------
!       *CALL* *DYNFPOS*

!        EXPLICIT ARGUMENTS
!        --------------------

!        IMPLICIT ARGUMENTS
!        --------------------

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
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!    R. El Khatib : 01-04-10 systematic go to spectral space if any spectral fit
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!    R. El Khatib : 03-08-26 LFPMAT (bugfix)
!    M.Hamrud      01-Oct-2003 CY28 Cleaning
!    R. El Khatib : 04-08-10 optimisation
!    K. Yessad    : Nov 2010 new treatment for stretched geometry.
!    R. El Khatib : 16-Jul-2012 move away from STEPO ; unfold last sequence (writes out)
!    R. El Khatib : 26-Jul-2012 Case NFPOS=928 for optimization and validation of NFPOS=2
!    R. El Khatib : 31-Jul-2012 Remove LDCONF
!    R. El Khatib : 07-Aug-2012 Single STEPO_FPOS sequencing
!    R. El Khatib : 22-Aug-2012 LHPOS
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!    R. El Khatib : 27-May-2013 Compute matrixes in the setup
!      R. El Khatib 17-Jul-2013 FABEC post-processing
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!     F. Vana  05-Mar-2015  Support for single precision
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE PARKIND1  ,ONLY : JPRD, JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMTIM   , ONLY : RSTART   ,RVSTART  ,RTIMEF
USE YOMFPDIM , ONLY : NFPGT1   ,NFPAUXB  ,NFPSPD   ,NFPDYNB  ,NAFPOS   ,&
 & NFPSPB  ,NFPGT0B  ,NFPSCA   ,NFPVEC   ,NFPSCAG  ,NFPVECG  ,&
 & NFPIVEC ,NFPISCA  ,NFPIVECG ,NFPISCAG ,NFPUVMN
USE YOMCT0   , ONLY : LALLOPR  ,LOPDIS
USE PTRFPB2  , ONLY : NFPVT0
USE YOMPFPB  , ONLY : GFPBUF   ,GFPBUF_DEP
USE YOMFPG   , ONLY : LHPOS    ,NFPDISTRIB

!     ------------------------------------------------------------------

IMPLICIT NONE

!     CLVFP : Configuration for vertical post-processing
!     CLHFP : Configuration for horizontal post-processing
!     CLLFP : Configuration for lagged post-processing
!     CLWFP : Configuration for I/Os

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
CHARACTER (LEN = 1) ::  CLVFP,CLHFP,CLLFP,CLWFP
CHARACTER(LEN=9) :: CLOPDIS ! config displayed for opdis

INTEGER(KIND=JPIM) :: IEN, IST, JSCAN

REAL(KIND=JPRD) :: ZCT, ZVT, ZWT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "user_clock.h"

#include "stepo_fpos.intfb.h"
#include "sufpconf.intfb.h"
#include "suvfpos.intfb.h"
#include "opdis.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DYNFPOS',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1. FIND SCANS TO PERFORM
!           ---------------------

IST=1
IEN=7

!*       2. LOOP ON SCANS
!           -------------

DO JSCAN=IST,IEN

!*     2.1 PREPARATIONS

!*     2.1.1 INITIALIZE CONFIGURATION

  CALL SUFPCONF(JSCAN,CLVFP,CLHFP,CLLFP,CLWFP,LHPOS)

!*     2.1.2 INITIALIZE VERTICAL AND HORIZONTAL POST-PROCESSING

  IF (CLLFP == '0') THEN
!   Normal scan
    CALL SUVFPOS(YDGEOMETRY%YRDIMV,CLVFP,NFPGT1,NFPAUXB,NFPSPD,NFPSPB,NFPVEC,NFPSCA,&
     & NFPGT0B,NFPDYNB,NFPVECG,NFPSCAG,NFPIVEC,NFPISCA,NFPIVECG,NFPISCAG,&
     & NFPUVMN)
    NAFPOS=0
  ELSE
!    First, find out if lagged vertical pp is effective :
    CALL SUVFPOS(YDGEOMETRY%YRDIMV,CLLFP,NFPGT1,NFPAUXB,NFPSPD,NFPSPB,NFPVEC,NFPSCA,&
     & NFPGT0B,NFPDYNB,NFPVECG,NFPSCAG,NFPIVEC,NFPISCA,NFPIVECG,NFPISCAG,&
     & NFPUVMN)
    IF (NFPDYNB > 0) THEN
!     scan starts on model fields
      CALL SUVFPOS(YDGEOMETRY%YRDIMV,CLVFP,NFPGT1,NFPAUXB,NFPSPD,NFPSPB,NFPVEC,NFPSCA,&
       & NFPGT0B,NFPDYNB,NFPVECG,NFPSCAG,NFPIVEC,NFPISCA,NFPIVECG,NFPISCAG,&
       & NFPUVMN)
      NAFPOS=NFPDYNB
    ELSE
!     No scan on this kind of level
      CYCLE
    ENDIF
  ENDIF

  IF (NFPDYNB > 0) THEN

!*       2.2 POST-PROCESSING STEP

!        2.2.1 VERTICAL POST-PROCESSING

    CALL USER_CLOCK(PELAPSED_TIME=ZWT,PTOTAL_CP=ZCT,PVECTOR_CP=ZVT)
    ZCT=ZCT-RSTART
    ZVT=ZVT-RVSTART
    ZWT=ZWT-RTIMEF
    RSTART=RSTART+ZCT
    RVSTART=RVSTART+ZVT
    RTIMEF=RTIMEF+ZWT

    IF (LOPDIS) THEN
      CLOPDIS(1:8)='FULLPOS-'
      IF (CLLFP=='0') THEN
        CLOPDIS(9:9)=CLVFP
      ELSE
        CLOPDIS(9:9)=CLLFP
      ENDIF
      CALL OPDIS(CLOPDIS,'DYNFPOS   ',ZCT,ZVT,ZWT,RSTART,RTIMEF)
    ENDIF

    CALL STEPO_FPOS(YDGEOMETRY,YDFIELDS,CLVFP,CLHFP,CLLFP,CLWFP)

  ENDIF ! NFPDYNB >0

ENDDO

IF (NFPVT0 > 0) THEN
  IF (NFPDISTRIB > 0) THEN
    DEALLOCATE(GFPBUF)
  ELSE
    DEALLOCATE(GFPBUF_DEP)
    NULLIFY(GFPBUF)
  ENDIF
  IF (LALLOPR) THEN
    WRITE(NULOUT,'(1X,''ARRAY '',A10,'' DEALLOCATED '')') 'GFPBUF   '
  ENDIF
ELSE
! GFPBUF may have been allocated via a call to gridfpos
  IF (ASSOCIATED(GFPBUF)) DEALLOCATE(GFPBUF)
ENDIF

! ---------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DYNFPOS',1,ZHOOK_HANDLE)
END SUBROUTINE DYNFPOS
