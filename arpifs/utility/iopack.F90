SUBROUTINE IOPACK(CDCONF)

!**** *IOPACK*  - input/output handling during integration

!     Purpose.
!     --------
!     Write or read the trajectory, write history file ,write out
!     post-processed data or create restart files.

!**   Interface.
!     ----------
!        *CALL* *IOPACK(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------


!        Implicit arguments :      None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*
!        David Dent                         *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-08-02
!        Version 1: 92-04-06
!        Modified 94-03-09 L.Labbe : CDCONF='V' read verification file (821)
!        Modified 94-04-06 R. El Khatib Full-POS implementation
!        Modified 94-05-10 M.Hamrud ( Move writing of restart files)
!        Modified 94-07-28 J.N. Thepaut (IO on the increments : TL version of
!                                        the incremental)
!        Modified 94-10-27 J.N. Thepaut (Cleaning)
!        Modified 95-07-21 A. Horanyi for ALADIN
!        Modified 95-07-21 R. El Khatib Full-POS ALADIN
!        Modified 95-12-20 J.N. Thepaut (introduction of Full Pos in incremental)
!        Modified 96-09-25 F Ranier : CDCONF='V' read verification file (801)
!        Modified 96-11    M.Janiskova (writing data for simpl.rad.scheme)
!        Modified 97-08-04 G.Hello : read external files or traj (801)
!        Modified 97-10-30 F.Veerse  (No call to WRTTL at DMN)
!        Modified 97-05-23 L. Dragulanescu : ALADIN 3DVAR
!        Modified 98-09-24 C. Fischer+C. Soci: read traj in core if NTRAJE=0
!        Modified 98-10-14 R. El Khatib Full-POS Aladin extension zone
!        Modified 99-02-17 by K. YESSAD: options LRETCFOU, LWRTCFOU.
!        Modified 99-01-11 R. El Khatib Remove wrsfpmio (old-fashionned) ;
!                                       EZOBUF allocated/released here
!                                       FPEZO2H called with CDCONF
!                                       Simplify fullpos control
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LARPEGEF ,NCONF    ,NSTOP    ,LCRAYPVP ,&
            &LFDBOP   ,LOBSC1   ,LOBSREF ,LELAM    ,LRPLANE  ,&
            &LWRTC    ,LTRAJ    ,LMESSP  ,LWRTCFOU
USE YOMCT0B  , ONLY : LECMWF
USE YOMCT1   , ONLY : NTRAJE
USE YOMCT3   , ONLY : NSTEP
USE YOMVAR   , ONLY : NSIM4D
USE YOMVRTL  , ONLY : LTLINT
USE YOMVFP   , ONLY : LARCHFP
USE YOMFPC   , ONLY : CFPFMT
USE YOMMP    , ONLY : NOUTTYPE
USE YOMSENS  , ONLY : NJROPT
USE YOMVAR   , ONLY : LTRREF
USE YOMFPG   , ONLY : LFPEZO
USE YOMFPEZO , ONLY : EZOBUF   ,NLENEDFPBL

IMPLICIT NONE

CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: IOUTTYPE

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL801, LLA, LLB, LLC, LLE, LLFDBOP, LLHS,&
           &LLI, LLJ, LLL, LLR, LLT, LLUPTRA, LLV


!     ------------------------------------------------------------------

!*       1.    WRITE TRAJECTORY.
!              -----------------

CALL GSTATS(11,0)
LLA  = CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'D'
LLB  = CDCONF == 'B'
LLC  = CDCONF == 'C'
LLE  = CDCONF == 'E'
LLI  = CDCONF == 'I'
LLJ  = CDCONF == 'J'
LLR  = CDCONF == 'F'.OR.CDCONF == 'R'
LLT  = CDCONF == 'T'
LLL  = CDCONF == 'L'
LLV  = CDCONF == 'V'
LLHS = CDCONF == 'E'.OR.CDCONF == 'U'.OR.CDCONF == 'Y'.OR.&
       &CDCONF == 'M'.OR.CDCONF == 'Z'
LLUPTRA=NCONF == 131.AND.NSIM4D == 0.AND.LOBSREF
LL801=NSTEP == NSTOP.AND.NCONF == 801.AND..NOT.LTLINT

IF(NCONF/100 == 1) THEN
  LLFDBOP=LFDBOP
  LFDBOP=.FALSE.
  IOUTTYPE=NOUTTYPE
  NOUTTYPE=1
ENDIF

IF (LLT) THEN
  IF (NTRAJE == 0) THEN
    CALL COPTRA(CDCONF)
    IF (LELAM) CALL ECOPTRA(CDCONF)
  ELSE
    IF(LOBSC1) THEN
      IF (LCRAYPVP.AND.LECMWF) CALL WRTTL(CDCONF)
      IF (LELAM) CALL ECOPTRA(CDCONF)
    ELSE
      CALL WRTRA(CDCONF)
      IF (LELAM) CALL ECOPTRA(CDCONF)
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       2.   READ TRAJECTORY.
!             ----------------

IF(LLB) THEN
  IF(NTRAJE == 0) THEN
    IF (LL801.AND. NJROPT == 1) THEN
      IF (.NOT.LTRREF.AND..NOT.LTRAJ) THEN
        CALL COPTRA(CDCONF)
        IF (LELAM) CALL ECOPTRA(CDCONF)
      ELSE
        CALL RD801
      ENDIF
    ELSE
      CALL COPTRA(CDCONF)
      IF (LELAM) CALL ECOPTRA(CDCONF)
    ENDIF
  ELSE
    IF(LOBSC1.OR.LLUPTRA) THEN
      IF (LARCHFP) THEN
        CALL RDFPINC
      ELSE
        CALL RDTTL(CDCONF)
      ENDIF
      IF (LELAM) CALL ECOPTRA(CDCONF)
    ELSEIF(LL801.AND. NJROPT == 1) THEN
      IF (LELAM.AND..NOT.LTRAJ.AND..NOT.LTRREF) THEN
        CALL RDTRA(CDCONF)
        CALL ECOPTRA(CDCONF)
      ELSE
        CALL RD801
      ENDIF
    ELSE
      CALL RDTRA(CDCONF)
      IF (LELAM) CALL ECOPTRA(CDCONF)
    ENDIF
  ENDIF
ENDIF
IF(LLV) THEN
  IF(NCONF == 821.OR.((NCONF == 801).AND.(NJROPT == 1)))THEN
    IF(NTRAJE == 0) THEN
      CALL COPTRA(CDCONF)
      IF (LELAM) THEN
        CALL ECOPTRA(CDCONF)
        CALL ADD3TO5
        CALL SUSPE0
        CALL SUESPE0
      ENDIF
    ELSEIF (LELAM) THEN
      CALL RDTRA(CDCONF)
      CALL ECOPTRA(CDCONF)
      CALL ADD3TO5
      CALL SUSPE0
      CALL SUESPE0
    ELSE
      CALL RD801
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       3.    WRITE RESTART FILES
!              -------------------


IF (LLR) THEN
  CALL WRRESF
ENDIF

!     ------------------------------------------------------------------

!*       4.    WRITE PRESSURE LEVEL DATA.
!              --------------------------


IF (LLC) THEN
  IF (LELAM) THEN
    IF (LMESSP) THEN
      CALL EWRPLPPDM(CDCONF)
    ELSE
      CALL EWRPLPPSM(CDCONF)
    ENDIF
  ELSE
    CALL WRPLPP(CDCONF)
  ENDIF
ENDIF


!     ------------------------------------------------------------------

!*       5.    WRITE MODEL LEVEL DATA.
!              -----------------------


IF (LLA) THEN
  IF (LELAM) THEN
    IF (LMESSP) THEN
      CALL EWRMLPPDM(CDCONF)
    ELSE
      CALL EWRMLPPSM(CDCONF)
    ENDIF
  ELSE
    CALL WRMLPP(CDCONF)
  ENDIF
ENDIF

IF (LLL) THEN
  IF (LELAM) THEN
    CALL ABOR1('IOPACK: ABOR1 CALLED')
  ELSE
    CALL WRMLPPL(CDCONF)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       6.    WRITE FULL POST-PROCESSING DATA
!              -------------------------------


IF(LLHS) THEN
  IF (.NOT.LARPEGEF) THEN
    IF (CDCONF == 'E') THEN
      CALL WRPLFP(CDCONF)
    ELSEIF (CDCONF == 'Y') THEN
      CALL WRPVLFP(CDCONF)
    ELSEIF (CDCONF == 'M') THEN
      CALL WRTHLFP(CDCONF)
    ELSE
      CALL WRMLFP(CDCONF)
    ENDIF
  ELSE
    IF (CFPFMT == 'MODEL') THEN
      IF (LRPLANE) THEN
        CALL ESPFP
      ENDIF
      CALL WRSFP(CDCONF)
    ELSE
      IF (LFPEZO) THEN
        ALLOCATE(EZOBUF(NLENEDFPBL))
        CALL FPEZO2H(CDCONF)
      ENDIF
      CALL WRHFP(CDCONF)
      IF (LFPEZO) THEN
        DEALLOCATE(EZOBUF)
      ENDIF
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------


!*       7.    WRITE INCREMENTS
!              -------------------


IF (LLI) THEN
  CALL WRINC
ENDIF

!     ------------------------------------------------------------------


!*       8.    READ INCREMENTS.
!              ----------------


IF (LLJ) THEN
  CALL RDRINC
ENDIF

!     ------------------------------------------------------------------

IF(NCONF/100 == 1) THEN
  LFDBOP=LLFDBOP
  NOUTTYPE=IOUTTYPE
ENDIF

!     ------------------------------------------------------------------

!*       9.  WRITE DATA FOR SIMPLIFIED RADIATION SCHEME


! * storage in spectral coefficients.
IF (LWRTC.AND.NSTEP == 2) THEN
  CALL WRMLPPTC
ELSE
  LWRTC=.FALSE.
ENDIF

! * storage in Fourier coefficients.
IF (LWRTCFOU.AND.NSTEP == 2) THEN
  CALL WRTCFOU
  LWRTCFOU=.FALSE.
ENDIF

CALL GSTATS(11,1)
RETURN
END SUBROUTINE IOPACK
