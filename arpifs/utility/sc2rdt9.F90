 SUBROUTINE SC2RDT9(LDFULLIMP,LDRDVCASRST9,KSTA,KEND,KJUMP &
 &,PDIVT9,PUT9,PVT9,PTT9,PQT9,PO3T9,PLT9,PIT9,PAT9,PSVT9,PSPT9 &
 &,PTT9L,PTT9M,PSPT9L,PSPT9M &
 &,PSPD9,PSVD9,PSPD9L,PSVD9L,PSPD9M,PSVD9M &
 &,PEDOTT9,PVCASRST9,PUNLT9,PVNLT9,PTNLT9,PSPNLT9,PSVDNLT9,PSPDNLT9,PYNLT9 &
 &,PCUNLT9 ,PCVNLT9 ,PCTNLT9 ,PCSPNLT9 ,PCSPDNLT9 ,PCSVDNLT9 &
 &,PVORT9,PUT9L,PVT9L &
 &,CDLOCK)

!**** *SC2RDT9* - Read in gridpoint array from work file

!     Purpose.  Read in the t-dt gridpoint array from work file
!     --------  or alternativly read from grid-point buffer.
!               Optionally the fields are unpacked after reading.
!               Release gridpoint array.

!**   Interface.
!     ----------
!        *CALL* *SC2RDT9(...)*

!        Explicit arguments :
!        --------------------
!        abbreviations: 
!         NH = non hydrostatic; NL = non linear; SI = semi-implicit.

!         INPUT:
!           LDFULLIMP    - predictor/corrector activated
!           LDRDVCASRST9 - .T.: need to read array PVCASRST9.
!           KSTA         - start of work.
!           KEND         - depth of work.
!           KJUMP        - jump.

!         OUTPUT:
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
!           PSPD9      - t-dt rescaled pressure departure 'P-hat' (NH).
!           PSVD9      - t-dt rescaled pseudo vertical divergence 'd-hat' (NH).
!           PSPD9L     - zonal derivative of t-dt 'P-hat' (NH).
!           PSVD9L     - zonal derivative of t-dt 'd-hat' (NH).
!           PSPD9M     - meridian derivative of t-dt 'P-hat' (NH).
!           PSVD9M     - meridian derivative of t-dt 'd-hat' (NH).
!           PEDOTT9    - t-dt 'eta dot' (used in SL2TL for traj research).
!           PVCASRST9  - t-dt "(a/rs)" (used in SL2TL for traj research).
!           PUNLT9     - t-dt NL term for extrapolation in 2TLSL U-wind eqn. (predictor)
!           PVNLT9     - t-dt NL term for extrapolation in 2TLSL V-wind eqn. (predictor)
!           PTNLT9     - t-dt NL term for extrapolation in 2TLSL T eqn. (predictor)
!           PSPNLT9    - t-dt NL term for extrapolation in 2TLSL continuity eq. (predictor)
!           PSVDNLT9   - t-dt NL term for extrapolation in 2TLSL 'd-hat' eqn. (predictor)
!           PSPDNLT9   - t-dt NL term for extrapolation in 2TLSL 'P-hat' eqn. (predictor)
!           PYNLT9     - t-dt NL term for extrapolation in 2TLSL eqns,
!                        relative to the 'Y' term (NL SI terms).
!          PCUNLT9      - nonlinear term in U-equn at t. (corrector)
!          PCVNLT9      - nonlinear term in V-equn at t. (corrector)
!          PCTNLT9      - nonlinear term in T-equn at t. (corrector)
!          PCSPDNLT9    - nonlinear term in "P-hat"-equn at t. (corrector)
!          PCSVDNLT9    - nonlinear term in "d-hat"-equn at t. (corrector)
!          PCSPNLT9    - nonlinear term in continuity-equn at t      (corrector)

!           PVORT9     - t-dt vorticity.
!           PUT9L      - zonal derivative of t-dt U-wind.
!           PVT9L      - zonal derivative of t-dt V-wind.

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
!      MIOREAD
!      Is called by CPG, CPGAD, CPGTL, CPG2, CPG2AD, CPG2TL.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        MIO documentation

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
!        Modified : 98-01-07 E.Holm - Include spectral ozone switch
!        Modified : 98-01-19 C. Temperton - 2TL SL scheme for SWE model
!        Modified : 98-07-31 by K. YESSAD: cleanings
!          - No longer third dimension to 'NLT9' arrays (removal of VESLA).
!          - Correction of false comments.
!          - Complete declaration of dummy arguments.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        D.Salmond (15-10-01) FULLIMP mods
!        R. El Khatib : 01-08-07 Pruning options
!        Modified 01-07-10 by K. YESSAD: relaxation of thin layer hyp for SL2TL.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        J.Vivoda (03-2002) PC scheme for NH dynamics (PC_XXXX keys)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFTHER   ,NFPASS   ,&
            &NPROMA   ,NPROMVC  ,LGPO3    ,LGPL     ,LGPI     ,LGPA     ,&
            &LSPO3    ,LSPL     ,LSPI     ,LSPA
USE YOMCT0   , ONLY : LTWOTL    ,LNHDYN   ,LVSLWBC  ,&
            &LPC_NESC  ,LPC_XIDT ,LPC_OLD, LPC_FULL, LPC_NOTR
USE YOMGT9B  , ONLY : GT9BUF

!     ------------------------------------------------------------------

IMPLICIT NONE

! * INPUT:
LOGICAL,INTENT(IN)   ::  LDFULLIMP
LOGICAL,INTENT(IN)   ::  LDRDVCASRST9
INTEGER_M,INTENT(IN) ::  KSTA
INTEGER_M,INTENT(IN) ::  KEND
INTEGER_M,INTENT(IN) ::  KJUMP

! * OUTPUT:
REAL_B,INTENT(OUT) ::  PDIVT9  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PUT9    (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PVT9    (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PTT9    (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PQT9    (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PO3T9   (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PLT9    (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PIT9    (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PAT9    (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PSVT9   (NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(OUT) ::  PSPT9   (NPROMA)
REAL_B,INTENT(OUT) ::  PTT9L   (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PTT9M   (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PSPT9L  (NPROMA)
REAL_B,INTENT(OUT) ::  PSPT9M  (NPROMA)
REAL_B,INTENT(OUT) ::  PSPD9   (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PSVD9   (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PSPD9L  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PSVD9L  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PSPD9M  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PSVD9M  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PEDOTT9 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PVCASRST9(NPROMVC,NFLEVG)
REAL_B,INTENT(OUT) ::  PUNLT9  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PVNLT9  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PTNLT9  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PSPNLT9 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PSVDNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PSPDNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PYNLT9  (NPROMA,NFLEVG)

REAL_B,INTENT(OUT) ::  PCUNLT9  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PCVNLT9  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PCTNLT9  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PCSPNLT9 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PCSVDNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PCSPDNLT9(NPROMA,NFLEVG)


REAL_B,INTENT(OUT) ::  PVORT9  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PUT9L   (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) ::  PVT9L   (NPROMA,NFLEVG)

! * INPUT-TEST:
CHARACTER*7,INTENT(IN) :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IBLOCKS, IJUMP, ILENB, IPCKUNIT,&
             &ISTAGPB, IWORDS, JF, JVAR,&
             &IPACK, IEXPB, IFIELDS


INTERFACE
#include "emptb.h"
END INTERFACE

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'SC2RDT9') CALL ABOR1('SC2RDT9: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

IPACK = GT9BUF%IPACK
IEXPB = 6
IFIELDS = GT9BUF%IFIELDS

!*       1.    READ IN GRIDPOINT ARRAY.
!              ------------------------

!*       1.1       CALCULATE LENGTHS

IWORDS = KEND-KSTA+1

!*       1.2       READ IN BUFFER

ILENB   = GT9BUF%IBLEN
IJUMP=KJUMP-1
IF (IPACK == 1) THEN
  ISTAGPB = 1+IJUMP*IFIELDS
ELSE
!         * It is assumed that GT9BUF data always is read/written in
!           NPROMA chunks (except for the last potentially smaller chunk).
!           Restrictions are necessary because reading/writing of packed
!           data has to start on a word boundary.
  IBLOCKS=IJUMP/NPROMA
  IF (IBLOCKS*NPROMA /= IJUMP)&
   &CALL ABOR1('SC2RDT9: INCONSISTENT WRITING OF PACKED DATA')
  IPCKUNIT = (NPROMA+IPACK-1)/IPACK
  ISTAGPB = 1+IPCKUNIT*IBLOCKS*IFIELDS
ENDIF

IF (LTWOTL) THEN
  DO JF=1,NFLEVG
    CALL EMPTB(IWORDS,PUT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
    CALL EMPTB(IWORDS,PVT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
    IF (NFLEVG > 1) THEN
      CALL EMPTB(IWORDS,PEDOTT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
      IF (LDRDVCASRST9) THEN
        CALL EMPTB(IWORDS,PVCASRST9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
      ENDIF
      IF( (LPC_NESC.AND.LPC_XIDT).OR..NOT.LPC_NESC )THEN
        CALL EMPTB(IWORDS,PUNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
        CALL EMPTB(IWORDS,PVNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
      ENDIF
    ENDIF
    IF (NFTHER > 0) THEN
      IF(LDFULLIMP.OR.LPC_FULL)THEN
        CALL EMPTB(IWORDS,PTT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
        CALL EMPTB(IWORDS,PQT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
        CALL EMPTB(IWORDS,PTT9L(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
        CALL EMPTB(IWORDS,PTT9M(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
      ENDIF
      IF( (LPC_NESC.AND.LPC_XIDT).OR..NOT.LPC_NESC )THEN
        CALL EMPTB(IWORDS,PTNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
      ENDIF
    ENDIF
    IF( (LPC_NESC.AND.LPC_XIDT).OR..NOT.LPC_NESC )THEN
      CALL EMPTB(IWORDS,PSPNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
    ENDIF
    IF(LDFULLIMP.OR.LPC_FULL)THEN
      IF(LSPO3.OR.LGPO3) THEN
        CALL EMPTB(IWORDS,PO3T9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
      ENDIF
      IF(LSPL.OR.LGPL) THEN
        CALL EMPTB(IWORDS,PLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
      ENDIF
      IF(LSPI.OR.LGPI) THEN
        CALL EMPTB(IWORDS,PIT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
      ENDIF
      IF(LSPA.OR.LGPA) THEN
        CALL EMPTB(IWORDS,PAT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
      ENDIF
      IF(LNHDYN) THEN
        CALL EMPTB(IWORDS,PSPD9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
        CALL EMPTB(IWORDS,PSVD9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
        CALL EMPTB(IWORDS,PSPD9L(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
        CALL EMPTB(IWORDS,PSVD9L(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
        CALL EMPTB(IWORDS,PSPD9M(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
        CALL EMPTB(IWORDS,PSVD9M(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
      ENDIF
    ENDIF
    IF( LPC_FULL.OR.LPC_NOTR )THEN
        IF (NFLEVG > 1) THEN
           CALL EMPTB(IWORDS,PCUNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
            &IPACK,IEXPB)
           CALL EMPTB(IWORDS,PCVNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
            &IPACK,IEXPB)
        ENDIF
        IF (NFTHER > 0) THEN
           CALL EMPTB(IWORDS,PCTNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
            &IPACK,IEXPB)
        ENDIF
        CALL EMPTB(IWORDS,PCSPNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
        IF (LNHDYN) THEN
          CALL EMPTB(IWORDS,PCSVDNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
           &IPACK,IEXPB)
          CALL EMPTB(IWORDS,PCSPDNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
           &IPACK,IEXPB)
        ENDIF
    ENDIF
    IF(LNHDYN) THEN
      IF( (LPC_NESC.AND.LPC_XIDT).OR..NOT.LPC_NESC )THEN
        CALL EMPTB(IWORDS,PSVDNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,&
         &ISTAGPB,IPACK,IEXPB)
        CALL EMPTB(IWORDS,PSPDNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,&
         &ISTAGPB,IPACK,IEXPB)
      ENDIF
      IF(LPC_OLD)THEN
        CALL EMPTB(IWORDS,PYNLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
         &IPACK,IEXPB)
      ENDIF
    ENDIF
  ENDDO
  IF(LDFULLIMP.OR.LPC_FULL)THEN
    DO JVAR=1,NFPASS
      DO JF=1,NFLEVG
        CALL EMPTB(IWORDS,PSVT9(KSTA,JF,JVAR),GT9BUF%GPBUF,&
         &ILENB,ISTAGPB,IPACK,IEXPB)
      ENDDO
    ENDDO
    CALL EMPTB(IWORDS,PSPT9(KSTA),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
    CALL EMPTB(IWORDS,PSPT9L(KSTA),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
    CALL EMPTB(IWORDS,PSPT9M(KSTA),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
  ENDIF
ELSE
  DO JF=1,NFLEVG
    CALL EMPTB(IWORDS,PDIVT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
    CALL EMPTB(IWORDS,PUT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
    CALL EMPTB(IWORDS,PVT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
    IF (LVSLWBC) THEN
      CALL EMPTB(IWORDS,PVORT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
      CALL EMPTB(IWORDS,PUT9L(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
      CALL EMPTB(IWORDS,PVT9L(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
    ENDIF
    IF(NFTHER > 0) THEN
      CALL EMPTB(IWORDS,PTT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
      CALL EMPTB(IWORDS,PQT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
      CALL EMPTB(IWORDS,PTT9L(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
      CALL EMPTB(IWORDS,PTT9M(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
    ENDIF
    IF(LSPO3.OR.LGPO3) THEN
      CALL EMPTB(IWORDS,PO3T9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
    ENDIF
    IF(LSPL.OR.LGPL) THEN
      CALL EMPTB(IWORDS,PLT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
    ENDIF
    IF(LSPI.OR.LGPI) THEN
      CALL EMPTB(IWORDS,PIT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
    ENDIF
    IF(LSPA.OR.LGPA) THEN
      CALL EMPTB(IWORDS,PAT9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
    ENDIF
    IF(LNHDYN) THEN
      CALL EMPTB(IWORDS,PSPD9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
      CALL EMPTB(IWORDS,PSVD9(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
      CALL EMPTB(IWORDS,PSPD9L(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
      CALL EMPTB(IWORDS,PSVD9L(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
      CALL EMPTB(IWORDS,PSPD9M(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
      CALL EMPTB(IWORDS,PSVD9M(KSTA,JF),GT9BUF%GPBUF,ILENB,ISTAGPB,&
       &IPACK,IEXPB)
    ENDIF
  ENDDO

  DO JVAR=1,NFPASS
    DO JF=1,NFLEVG
      CALL EMPTB(IWORDS,PSVT9(KSTA,JF,JVAR),GT9BUF%GPBUF,ILENB,&
       &ISTAGPB,&
       &IPACK,IEXPB)
    ENDDO
  ENDDO
  
  CALL EMPTB(IWORDS,PSPT9(KSTA),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
  CALL EMPTB(IWORDS,PSPT9L(KSTA),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
  CALL EMPTB(IWORDS,PSPT9M(KSTA),GT9BUF%GPBUF,ILENB,ISTAGPB,IPACK,IEXPB)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SC2RDT9


