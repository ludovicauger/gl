SUBROUTINE DYNFPOS(YDFPUSERGEO,YDGEOMETRY,YDGMV,YDGFL,YDSURF,YDCFU,YDXFU,YDMODEL,YDFPFIELDS,KITER,KDATEF,KSTEP)

!**** *DYNFPOS*  - Full Post-Processing of dynamics

!     PURPOSE.
!     --------
!        Performs vertical then horizontal post-processing on dynamical fields

!**   INTERFACE.
!     ----------
!       *CALL* *DYNFPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!           KITER : iteration step of post-processing (to feed opdis)
!           KSTEP : model time step (to optionally use a time stamp for the output filename)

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
!      R. El Khatib 08-Dec-2015 Move I/O part from stepo_fpos
!      R. El Khatib 09-Dec-2015 NFPWRITE
!      R. El Khatib 10-Dec-2015 KSTEP
!      R. El Khatib 22-Feb-2016 KITER
!      R. El Khatib : 23-Aug-2016 KDATEF in argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE YOMGMV             , ONLY : TGMV
USE YOMGFL             , ONLY : TGFL
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMCFU             , ONLY : TCFU
USE YOMXFU             , ONLY : TXFU
USE TYPE_MODEL         , ONLY : MODEL
USE TYPE_FPFIELDS      , ONLY : TFPFIELDS
USE TYPE_FPUSERGEO     , ONLY : TFPUSERGEO
USE PARKIND1           , ONLY : JPRD, JPIM     ,JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK
USE YOMLUN             , ONLY : NULOUT
USE YOMTIM             , ONLY : RSTART   ,RVSTART  ,RTIMEF
USE YOMFPDIM           , ONLY : NFPGT1   ,NFPAUXB  ,NFPSPD   ,NFPDYNB  ,NAFPOS   ,&
 &                              NFPSPB  ,NFPGT0B  ,NFPSCA   ,NFPVEC   ,NFPSCAG  ,NFPVECG  ,&
 &                              NFPIVEC ,NFPISCA  ,NFPIVECG ,NFPISCAG ,NFPUVMN
USE YOMCT0             , ONLY : LOPDIS, LARPEGEF
USE YOMFPG             , ONLY : LHPOS, NFPDISTRIB
USE YOMFPSP            , ONLY : SPBFP, UMEAN, VMEAN
USE YOMFP4L            , ONLY : NFPSSETG, CFPSPREF, CFPSSUFF, NFPSGRIB, LFPSSRFG, LFPSRFL, &
 &                              CFPGPREF, CFPGSUFF, NFPGGRIB, NINDFPL, NDOMFPL, RFPSLEVG, RLEVFPL
USE YOMDFPB            , ONLY : HFPBUF, HFPBUF_DEP
USE YOMFPC             , ONLY : LALLOFP, CFPFMT
USE PTRFPB2            , ONLY : NFPVT0
USE YOMPFPB            , ONLY : GFPBUF   ,GFPBUF_DEP
USE YOMFPIOS           , ONLY : NFPWRITE
USE YOMVPOS            , ONLY : XFPLEV, QFPTYPE
USE TYPE_FPRQDYNS      , ONLY : ALLOCATE_FPRQDYN, INQUIRE_FPRQDYN, DEALLOCATE_FPRQDYN
USE PARFPOS            , ONLY : JPOSDYN
USE YOM4FPOS           , ONLY : NOFPP,NOFPH,NOFPTH,NOFPPV,NOFPI,NOFPS,NOFPF
!     ------------------------------------------------------------------

IMPLICIT NONE

!     CLVFP : Configuration for vertical post-processing
!     CLHFP : Configuration for horizontal post-processing
!     CLLFP : Configuration for lagged post-processing
!     CLWFP : Configuration for I/Os

TYPE (TFPUSERGEO) ,INTENT(IN)    :: YDFPUSERGEO(:)
TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)        ,INTENT(IN)    :: YDGMV
TYPE(TGFL)        ,INTENT(IN)    :: YDGFL
TYPE(TSURF)       ,INTENT(IN)    :: YDSURF
TYPE(TCFU)        ,INTENT(INOUT) :: YDCFU
TYPE(TXFU)        ,INTENT(INOUT) :: YDXFU
TYPE(MODEL)       ,INTENT(INOUT) :: YDMODEL
TYPE (TFPFIELDS)  ,INTENT(IN)    :: YDFPFIELDS
INTEGER(KIND=JPIM),INTENT(IN)    :: KITER
INTEGER(KIND=JPIM),INTENT(IN) :: KDATEF(:)
INTEGER(KIND=JPIM),INTENT(IN), OPTIONAL :: KSTEP

CHARACTER (LEN = 1) ::  CLVFP,CLHFP,CLLFP,CLWFP,CLSCAN(7)
CHARACTER(LEN=9) :: CLOPDIS ! config displayed for opdis
CHARACTER(LEN=33) :: CLFMT0='(1X,''ARRAY '',A10,'' DEALLOCATED '')'

INTEGER(KIND=JPIM) :: JSCAN, IFPXLV, IFPDOM

REAL(KIND=JPRD) :: ZCT, ZVT, ZWT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "user_clock.h"

#include "stepo_fpos.intfb.h"
#include "sufpconf.intfb.h"
#include "opdis.intfb.h"
#include "espfp.intfb.h"
#include "fpgpnorm.intfb.h"
#include "fpspnorms.intfb.h"
#include "iofpos.intfb.h"
#include "suvfposl.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DYNFPOS',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IFPXLV=MAX(MAXVAL(NOFPP(:)),MAXVAL(NOFPH(:)),MAXVAL(NOFPTH(:)),MAXVAL(NOFPPV(:)),&
 & MAXVAL(NOFPI(:)),MAXVAL(NOFPS(:)),MAXVAL(NOFPF(:)),YDGEOMETRY%YRDIMV%NFLEVG)

ALLOCATE(XFPLEV(IFPXLV))
IF(LALLOFP) WRITE(NULOUT,9) 'XFPLEV   ',SIZE(XFPLEV   ),SHAPE(XFPLEV   )

IFPDOM=SIZE(YDFPUSERGEO)
CALL ALLOCATE_FPRQDYN(QFPTYPE,IFPDOM,IFPXLV,JPOSDYN)
IF(LALLOFP) CALL INQUIRE_FPRQDYN(QFPTYPE,'QFPTYPE',NULOUT)

!*       2. LOOP ON SCANS
!           -------------

CLSCAN(1)='B'
CLSCAN(2)='H'
CLSCAN(3)='V'
CLSCAN(4)='T'
CLSCAN(5)='S'
CLSCAN(6)='K'
CLSCAN(7)='F'

DO JSCAN=1,7

!*     2.1 INITIALIZE CONFIGURATION

  CALL SUFPCONF(YDFPFIELDS,IFPXLV,LHPOS,YDGEOMETRY%YRDIMV%NFLEVG,CLSCAN(JSCAN),CLVFP,CLHFP,CLLFP,CLWFP,&
   & NFPGT1,NFPAUXB,NFPSPD,NFPSPB,NFPVEC,NFPSCA,NFPGT0B,NFPDYNB,NFPVECG,NFPSCAG,&
   & NFPIVEC,NFPISCA,NFPIVECG,NFPISCAG,NFPUVMN,NAFPOS)

  IF (NFPDYNB > 0) THEN

!*       2.2 POST-PROCESSING STEP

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
      CALL OPDIS(CLOPDIS,'DYNFPOS   ',ZCT,ZVT,ZWT,RSTART,RTIMEF,KITER)
    ENDIF

    CALL STEPO_FPOS(YDFPUSERGEO,YDGEOMETRY,YDGMV,YDGFL,YDSURF,YDCFU,YDXFU,YDMODEL,YDFPFIELDS,CLVFP,CLHFP,CLLFP,IFPXLV)

!*       2.2 I/Os and computation of norms

!   Allocate and initialize IO descriptors
    CALL SUVFPOSL(IFPDOM,CLWFP)

!   Unless there is a good reason for not doing it (like : re-entering data in
!   model), the mapping is applied for LAM :
    IF (CFPFMT == 'MODEL' .AND. SIGN(1._JPRB,YDFPUSERGEO(1)%FPRPK) > 0._JPRB) THEN
      CALL ESPFP
    ENDIF

!   Physical I/O
    IF (NFPWRITE == 1) CALL IOFPOS(YDFPUSERGEO,YDGEOMETRY,YDSURF,YDXFU,YDMODEL,YDFPFIELDS,CLWFP,KDATEF,KSTEP=KSTEP)

!*  SPECTRAL NORMS

    IF (ALLOCATED(SPBFP)) THEN
      IF (LARPEGEF) THEN
        CALL FPSPNORMS(PSPEC=SPBFP,KVSET=NFPSSETG,LDSURF=LFPSSRFG,CDPREF=CFPSPREF,&
         & PLEV=RFPSLEVG,CDNAME=CFPSSUFF,CDCONF=CLWFP)
      ELSE
        CALL FPSPNORMS(PSPEC=SPBFP,KVSET=NFPSSETG,LDSURF=LFPSSRFG,CDPREF=CFPSPREF,&
         & PLEV=RFPSLEVG,KGRIB=NFPSGRIB,CDCONF=CLWFP)
      ENDIF
    ENDIF

!*      GRIDPOINT NORMS

    IF (ASSOCIATED(HFPBUF)) THEN      
      IF (SIZE(HFPBUF,DIM=2) > 0) THEN
        IF (LARPEGEF) THEN
          CALL FPGPNORM(PGP=HFPBUF,LDSURF=LFPSRFL,CDPREF=CFPGPREF,PLEV=RLEVFPL,KDOM=NDOMFPL,&
           & KDOMPTR=NINDFPL,CDNAME=CFPGSUFF,CDCONF=CLWFP)
        ELSE
          CALL FPGPNORM(PGP=HFPBUF,LDSURF=LFPSRFL,CDPREF=CFPGPREF,PLEV=RLEVFPL,KDOM=NDOMFPL,&
           & KDOMPTR=NINDFPL,KGRIB=NFPGGRIB,CDCONF=CLWFP)
        ENDIF
      ENDIF
    ENDIF

!   Deallocate descriptors
    CALL SUVFPOSL(IFPDOM)
  

!   Deallocate remaining data arrays in modules

    IF (ALLOCATED(SPBFP)) THEN
      DEALLOCATE(SPBFP,UMEAN,VMEAN)
      IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'SPBFP    '
      IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'UMEAN    '
      IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'VMEAN    '
    ENDIF

    IF (NFPDISTRIB > 0) THEN
      IF (ASSOCIATED(HFPBUF)) THEN      
        DEALLOCATE(HFPBUF)
        NULLIFY(HFPBUF)
        IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'HFPBUF   '
      ENDIF
    ELSE
      IF (ALLOCATED(HFPBUF_DEP)) THEN      
        DEALLOCATE(HFPBUF_DEP)
        NULLIFY(HFPBUF)
        IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'HFPBUF_DEP'
      ELSE
        IF (ASSOCIATED(HFPBUF)) THEN      
          DEALLOCATE(HFPBUF)
          NULLIFY(HFPBUF)
          IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'HFPBUF   '
        ENDIF
      ENDIF
    ENDIF

    IF(ASSOCIATED(HFPBUF)) THEN
      NULLIFY(HFPBUF)
    ENDIF
    IF(ALLOCATED(HFPBUF_DEP))DEALLOCATE(HFPBUF_DEP)

  ENDIF ! NFPDYNB >0

ENDDO

DEALLOCATE(XFPLEV)
CALL DEALLOCATE_FPRQDYN(QFPTYPE)

! Finish deallocation of gridpoint auxilary buffer
IF (NFPVT0 > 0) THEN
  IF (NFPDISTRIB > 0) THEN
    DEALLOCATE(GFPBUF)
  ELSE
    DEALLOCATE(GFPBUF_DEP)
    NULLIFY(GFPBUF)
  ENDIF
  IF (LALLOFP) THEN
    WRITE(NULOUT,'(1X,''ARRAY '',A10,'' DEALLOCATED '')') 'GFPBUF   '
  ENDIF
ELSE
! GFPBUF may have been allocated via a call to gridfpos
  IF (ASSOCIATED(GFPBUF)) DEALLOCATE(GFPBUF)
ENDIF

! ---------------------------------------------------------------------
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

IF (LHOOK) CALL DR_HOOK('DYNFPOS',1,ZHOOK_HANDLE)
END SUBROUTINE DYNFPOS
