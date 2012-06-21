SUBROUTINE SC2WRT9( &
 ! --- INPUT ------------------------------------------------------------------
 & LDFULLIMP,LDWRVCASRST9,KSTA,KEND,KJUMP &
 &,PDIVT9,PUT9,PVT9,PTT9,PQT9,PO3T9,PLT9,PIT9,PAT9,PSVT9,PSPT9 &
 &,PTT9L,PTT9M,PSPT9L,PSPT9M &
 &,PSPD9,PSVD9,PSVDAUX9,PSPD9L,PSVD9L,PSPD9M,PSVD9M &
 &,PEDOTT9,PVCASRST9,PUNLT9,PVNLT9,PTNLT9,PSPNLT9,PVWVNLT9,PSPDNLT9,PYNLT9 &
 &,PCUNLT9 ,PCVNLT9 ,PCTNLT9 ,PCSPNLT9 ,PCSPDNLT9 ,PCVWVNLT9 ,PCSVDAUXT9 &
 &,PVORT9,PUT9L,PVT9L,PNHXT9 &
 ! --- INPUT-TEST -------------------------------------------------------------
 &,CDLOCK)

!**** *SC2WRT9* - Write out gridpoint array to work file

!     Purpose.  Write out the gridpoint array to work file
!     --------  or alternativly copy to grid-point buffer.
!               Optionally the fields are packed before writing out.
!               Release gridpoint array.

!               --- Caution !!! ---------------------------------------
!               Case (LGWADV,LPC_NOTR)=(T,T) not yet coded.
!               Case (LGWADV,LPC_NESC)=(T,T) not yet coded.
!               Case (LGWADV,LPC_XIDT)=(T,T) not yet coded.
!               Case (LGWADV,LPC_FULL)=(T,T) not yet coded.
!               -------------------------------------------------------

!**   Interface.
!     ----------
!        *CALL* *SC2WRT9(...)*

!        Explicit arguments :
!        --------------------
!        abbreviations:
!         NH = non hydrostatic; NL = non linear; SI = semi-implicit.
!         Abbreviation "vwv" stands for "vertical wind variable".

!         INPUT:
!           LDFULLIMP  - predictor/corrector activated
!           LDWRVCASRST9 - .T.: need to write array PVCASRST9.
!           KSTA       - start of work.
!           KEND       - depth of work.
!           KJUMP      - jump.
!           PDIVT9     - t-dt divergence.
!           PUT9       - t-dt U-wind.
!           PVT9       - t-dt V-wind.
!           PTT9       - t-dt temperature.
!           PQT9       - t-dt moisture.
!           PO3T9      - t-dt grid-point ozone.
!           PLT9       - t-dt liquid water.
!           PIT9       - t-dt ice.
!           PAT9       - t-dt cloud fraction.
!           PSVT9      - t-dt passive scalars.
!           PSPT9      - t-dt ln(ps)
!           PTT9L      - zonal derivative of t-dt temperature.
!           PTT9M      - meridian derivative of t-dt temperature.
!           PSPT9L     - zonal derivative of t-dt ps or ln(ps).
!           PSPT9M     - meridian derivative of t-dt ps or ln(ps).
!           PSPD9      - t-dt rescaled pressure departure 'P' (NH).
!           PSVD9      - t-dt rescaled pseudo vertical divergence 'd' (NH).
!           PSVDAUX9   - t-dt auxiliary pseudo vert.divergence in NH (NVDVAR=4).
!           PSPD9L     - zonal derivative of t-dt 'P' (NH).
!           PSVD9L     - zonal derivative of t-dt 'd' (NH).
!           PSPD9M     - meridian derivative of t-dt 'P' (NH).
!           PSVD9M     - meridian derivative of t-dt 'd' (NH).
!           PEDOTT9    - t-dt 'eta dot' (used in SL2TL for traj research).
!           PVCASRST9  - t-dt "(a/rs)" (used in SL2TL for traj research).
!           PUNLT9     - t-dt NL term for extrapolation in 2TLSL U-wind eqn.
!           PVNLT9     - t-dt NL term for extrapolation in 2TLSL V-wind eqn.
!           PTNLT9     - t-dt NL term for extrapolation in 2TLSL T eqn.
!           PSPNLT9    - t-dt NL term for extrapolation in 2TLSL continuity eq.
!           PVWVNLT9   - t-dt NL term for extrapolation in 2TLSL 'vwv' eqn.
!           PSPDNLT9   - t-dt NL term for extrapolation in 2TLSL 'P-hat' eqn.
!           PYNLT9     - t-dt NL term for extrapolation in 2TLSL eqns,
!                        relative to the 'Y' term (NL SI terms).
!           PCUNLT9    - nonlinear term in U-equn at t. (corrector)
!           PCVNLT9    - nonlinear term in V-equn at t. (corrector)
!           PCTNLT9    - nonlinear term in T-equn at t. (corrector)
!           PCSPDNLT9  - nonlinear term in "P-hat"-equn at t. (corrector)
!           PCVWVNLT9  - nonlinear term in "vwv"-equn at t. (corrector)
!           PCSVDAUXT9 - term d3+X-d4 at t used if d4 in NH. (corrector)
!           PCSPNLT9   - nonlinear term in continuity-equn at t (corrector)
!           PVORT9     - t-dt vorticity.
!           PUT9L      - zonal derivative of t-dt U-wind.
!           PVT9L      - zonal derivative of t-dt V-wind.
!           PNHXT9     - term X for extrapolations if d4 used in NH.

!         INPUT-TEST:
!           CDLOCK     - contains the name of the current subroutine;
!                        is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      EMPTB
!      Is called by CPG_END, CPGAD, CPGTL, CPG2, CPG2AD, CPG2TL.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-08-01
!        Modified : 92-12-20 M.Hamrud - packing and compacting of fields
!        Modified OCT 1995 by K. YESSAD:
!          - Update dimension of P(X)NLT9 for accurate 2TL SL scheme.
!        Modified : 96-03 A. Untch - grid-point prognostic ozone
!        Modified : 96-05-05 L.Isaksen - Adapted for Message Passing
!        Modified MAY 1996 by K. YESSAD and R. BUBNOVA:
!          - SL scheme for non-hydrostatic model.
!        Modified : 98-01-08 E.Holm - Include spectral ozone switch
!        Modified : 98-01-19 C. Temperton - 2TL SL scheme for SWE
!        Modified : 98-07-31 by K. YESSAD: cleanings
!          - No longer third dimension to 'NLT9' arrays (removal of VESLA).
!          - Correction of false comments.
!          - Complete declaration of dummy arguments.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        D.Salmond (15-10-01) FULLIMP mods
!        R. El Khatib : 01-08-07 Pruning options
!        Modified 01-07-10 by K. YESSAD: relaxation of thin layer hyp for SL2TL.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        J.Vivoda (03-2002) PC scheme for NH dynamics (LPC_XXXX keys)
!        C. Moussy (02-09-10) reads t9 surface pressure and its derivatives when LTENC=T
!        P.Smolikova 02-09-30 : variable d4 in NH
!        Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!         semi-lag advection of vertical divergence in the NH model.
!        P.Smolikova 03-01-31 : variable d4 in 2tl PC NH
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSLEVW   ,NFLEVG   ,NFTHER   ,NFPASS   ,&
            &NPROMA   ,NPROMVC  ,LGPO3    ,LGPL     ,LGPI     ,LGPA     ,&
            &LSPO3    ,LSPL     ,LSPI     ,LSPA
USE YOMCT0   , ONLY : LTWOTL    ,LNHDYN   ,LVSLWBC ,&
            &LPC_NESC  ,LPC_XIDT ,LPC_OLD, LPC_FULL, LPC_NOTR, LTENC
USE YOMGT9B  , ONLY : GT9BUF
USE YOMDYNA  , ONLY : LGWADV,NVDVAR

!     ------------------------------------------------------------------

IMPLICIT NONE

! * INPUT:
LOGICAL,INTENT(IN)   ::  LDFULLIMP
LOGICAL,INTENT(IN)   ::  LDWRVCASRST9
INTEGER_M,INTENT(IN) ::  KSTA
INTEGER_M,INTENT(IN) ::  KEND
INTEGER_M,INTENT(IN) ::  KJUMP
REAL_B,INTENT(IN) ::  PDIVT9  (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PUT9    (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVT9    (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PTT9    (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PQT9    (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PO3T9   (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PLT9    (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PIT9    (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PAT9    (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSVT9   (NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(IN) ::  PSPT9   (NPROMA)
REAL_B,INTENT(IN) ::  PTT9L   (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PTT9M   (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSPT9L  (NPROMA)
REAL_B,INTENT(IN) ::  PSPT9M  (NPROMA)
REAL_B,INTENT(IN) ::  PSPD9   (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSVD9   (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSVDAUX9(NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSPD9L  (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSVD9L  (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSPD9M  (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSVD9M  (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PEDOTT9 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVCASRST9(NPROMVC,NFLEVG)
REAL_B,INTENT(IN) ::  PUNLT9  (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVNLT9  (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PTNLT9  (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PSPNLT9 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVWVNLT9(NPROMA,NSLEVW:NFLEVG)
REAL_B,INTENT(IN) ::  PSPDNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PYNLT9  (NPROMA,NFLEVG)

REAL_B,INTENT(IN) ::  PCUNLT9  (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PCVNLT9  (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PCTNLT9  (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PCSPNLT9 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PCVWVNLT9(NPROMA,NSLEVW:NFLEVG)
REAL_B,INTENT(IN) ::  PCSVDAUXT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PCSPDNLT9(NPROMA,NFLEVG)

REAL_B,INTENT(IN) ::  PVORT9  (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PUT9L   (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVT9L   (NPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PNHXT9  (NPROMA,NFLEVG)

! * INPUT-TEST:
CHARACTER*7,INTENT(IN) :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IBLOCKS, IJUMP, ILENB,&
             &IPCKUNIT, ISTAGPB, IWORDS, &
             &JF, JVAR, IPACK, IEXPB, IFIELDS


INTERFACE
#include "fillb.h"
END INTERFACE

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'SC2WRT9') CALL ABOR1('SC2WRT9: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

IPACK = GT9BUF%IPACK
IEXPB = 6
IFIELDS = GT9BUF%IFIELDS

!*       1.    WRITE OUT GRIDPOINT ARRAY.
!              --------------------------

!*       1.1       CALCULATE LENGTHS

IWORDS = KEND-KSTA+1

!*       1.2       WRITE OUT BUFFER

IJUMP=KJUMP-1
ILENB   = GT9BUF%IBLEN
IF (IPACK == 1) THEN
  ISTAGPB = 1+IJUMP*IFIELDS
ELSE
!         * It is assumed that GT9BUF data always is read/written in
!           NPROMA chunks (except for the last potentially smaller chunk).
!           Restrictions are necessary because reading/writing of packed
!           data has to start on a word boundary.
  IBLOCKS=IJUMP/NPROMA
  IF (IBLOCKS*NPROMA /= IJUMP)&
   &CALL ABOR1('SC2WRT9: INCONSISTENT WRITING OF PACKED DATA')
  IPCKUNIT = (NPROMA+IPACK-1)/IPACK
  ISTAGPB = 1+IPCKUNIT*IBLOCKS*IFIELDS
ENDIF

IF (LTWOTL) THEN
  DO JF=1,NFLEVG
    CALL FILLB(IWORDS,PUT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
    CALL FILLB(IWORDS,PVT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
    IF (NFLEVG > 1) THEN
      CALL FILLB(IWORDS,PEDOTT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
      IF (LDWRVCASRST9) THEN
        CALL FILLB(IWORDS,PVCASRST9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
      ENDIF
      IF( (LPC_NESC.AND.LPC_XIDT).OR..NOT.LPC_NESC )THEN
        CALL FILLB(IWORDS,PUNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
        CALL FILLB(IWORDS,PVNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
      ENDIF
    ENDIF
    IF (NFTHER > 0) THEN
      IF(LDFULLIMP.OR.LPC_FULL)THEN
        CALL FILLB(IWORDS,PTT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
        CALL FILLB(IWORDS,PQT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
        CALL FILLB(IWORDS,PTT9L(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
        CALL FILLB(IWORDS,PTT9M(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
      ENDIF
      IF( (LPC_NESC.AND.LPC_XIDT).OR..NOT.LPC_NESC )THEN
        CALL FILLB(IWORDS,PTNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
      ENDIF
    ENDIF
    IF( (LPC_NESC.AND.LPC_XIDT).OR..NOT.LPC_NESC )THEN
      CALL FILLB(IWORDS,PSPNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
    ENDIF
    IF(LDFULLIMP.OR.LPC_FULL)THEN
      IF(LSPO3.OR.LGPO3) THEN
        CALL FILLB(IWORDS,PO3T9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
      ENDIF
      IF(LSPL.OR.LGPL) THEN
        CALL FILLB(IWORDS,PLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
      ENDIF
      IF(LSPI.OR.LGPI) THEN
        CALL FILLB(IWORDS,PIT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
      ENDIF
      IF(LSPA.OR.LGPA) THEN
        CALL FILLB(IWORDS,PAT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
      ENDIF
      IF(LNHDYN) THEN
        CALL FILLB(IWORDS,PSPD9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
        CALL FILLB(IWORDS,PSVD9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
        CALL FILLB(IWORDS,PSPD9L(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
        CALL FILLB(IWORDS,PSVD9L(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
        CALL FILLB(IWORDS,PSPD9M(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
        CALL FILLB(IWORDS,PSVD9M(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
      ENDIF
    ENDIF
    IF( LPC_FULL.OR.LPC_NOTR )THEN
      IF (NFLEVG > 1) THEN
         CALL FILLB(IWORDS,PCUNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
          &IPACK,IEXPB)
         CALL FILLB(IWORDS,PCVNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
          &IPACK,IEXPB)
      ENDIF
      IF (NFTHER > 0) THEN
         CALL FILLB(IWORDS,PCTNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
          &IPACK,IEXPB)
      ENDIF
      CALL FILLB(IWORDS,PCSPNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
      IF (LNHDYN) THEN
        ! ??? PCVWVNLT9: code only valid for case LGWADV=false,
        !     case LGWADV=true to be done later
        !     (probably the same thing to do as for PVWVNLT9).
        CALL FILLB(IWORDS,PCVWVNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
        CALL FILLB(IWORDS,PCSPDNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
        IF (NVDVAR==4) THEN
          CALL FILLB(IWORDS,PCSVDAUXT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
           &IPACK,IEXPB)
        ENDIF
      ENDIF
    ENDIF
    IF(LNHDYN) THEN
      IF( (LPC_NESC.AND.LPC_XIDT).OR..NOT.LPC_NESC )THEN
        IF (LGWADV.AND.(JF == 1)) THEN
        ! * PVWVNLT9:
        !   do interlayer number zero just before interlayer number 1.
          CALL FILLB(IWORDS,PVWVNLT9(KSTA,0),GT9BUF%GPBUF,ILENB,&
           &ISTAGPB,IPACK,IEXPB)
        ENDIF
        CALL FILLB(IWORDS,PVWVNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,&
         &ISTAGPB,IPACK,IEXPB)
        CALL FILLB(IWORDS,PSPDNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,&
         &ISTAGPB,IPACK,IEXPB)
      ENDIF
      IF(LPC_OLD)THEN
        CALL FILLB(IWORDS,PYNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
      ENDIF
      IF (NVDVAR==4) THEN
        CALL FILLB(IWORDS,PNHXT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
      ENDIF
    ENDIF
  ENDDO
  IF(LDFULLIMP.OR.LPC_FULL)THEN
    DO JVAR=1,NFPASS
      DO JF=1,NFLEVG
        CALL FILLB(IWORDS,PSVT9(KSTA,JF,JVAR),GT9BUF%GPBUF,&
         &ILENB,ISTAGPB,IPACK,IEXPB)
      ENDDO
    ENDDO
   ENDIF
  IF (LDFULLIMP.OR.LPC_FULL.OR.LTENC) THEN  
    CALL FILLB(IWORDS,PSPT9(KSTA),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
    CALL FILLB(IWORDS,PSPT9L(KSTA),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
    CALL FILLB(IWORDS,PSPT9M(KSTA),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
  ENDIF
ELSE
  DO JF=1,NFLEVG
    CALL FILLB(IWORDS,PDIVT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
    CALL FILLB(IWORDS,PUT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
    CALL FILLB(IWORDS,PVT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
    IF (LVSLWBC) THEN
      CALL FILLB(IWORDS,PVORT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
      CALL FILLB(IWORDS,PUT9L(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
      CALL FILLB(IWORDS,PVT9L(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
    ENDIF
    IF(NFTHER > 0) THEN
      CALL FILLB(IWORDS,PTT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
      CALL FILLB(IWORDS,PQT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
      CALL FILLB(IWORDS,PTT9L(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
      CALL FILLB(IWORDS,PTT9M(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
    ENDIF
    IF(LSPO3.OR.LGPO3) THEN
      CALL FILLB(IWORDS,PO3T9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
    ENDIF
    IF(LSPL.OR.LGPL) THEN
      CALL FILLB(IWORDS,PLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
    ENDIF
    IF(LSPI.OR.LGPI) THEN
      CALL FILLB(IWORDS,PIT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
    ENDIF
    IF(LSPA.OR.LGPA) THEN
      CALL FILLB(IWORDS,PAT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
    ENDIF
    IF(LNHDYN) THEN
      CALL FILLB(IWORDS,PSPD9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
      CALL FILLB(IWORDS,PSVD9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
      IF (NVDVAR == 4) THEN
        CALL FILLB(IWORDS,PSVDAUX9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
      ENDIF
      CALL FILLB(IWORDS,PSPD9L(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
      CALL FILLB(IWORDS,PSVD9L(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
      CALL FILLB(IWORDS,PSPD9M(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
      CALL FILLB(IWORDS,PSVD9M(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
    ENDIF
  ENDDO

  DO JVAR=1,NFPASS
    DO JF=1,NFLEVG
      CALL FILLB(IWORDS,PSVT9(KSTA,JF,JVAR),GT9BUF%GPBUF,ILENB,&
       &ISTAGPB,&
       &IPACK,IEXPB)
    ENDDO
  ENDDO
  
  CALL FILLB(IWORDS,PSPT9(KSTA),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
  CALL FILLB(IWORDS,PSPT9L(KSTA),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
  CALL FILLB(IWORDS,PSPT9M(KSTA),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
ENDIF

IF (IFIELDS > 0) THEN
  GT9BUF%LFILLED=.TRUE.
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SC2WRT9


