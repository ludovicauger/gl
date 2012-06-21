SUBROUTINE SUSLB


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,LGPO3    ,LGPL     ,&
            &LGPI     ,LGPA     ,LSPQ     ,LSPO3    ,LSPL     ,&
            &LSPI     ,LSPA     ,NUNDEFLD
USE YOMSLPHY , ONLY : LSLPHY
USE YOMCT0   , ONLY : NPRINTLEV,LSLAG    ,LSPRT    ,&
! === begin of obsolete SLNI3TL scheme ========================================
            &LVENIN   ,&
! ===  end  of obsolete SLNI3TL scheme ========================================
            &LNHDYN   ,LALLOPR  ,LTWOTL  ,NCONF    ,LVERCOR
USE YOMDYN   , ONLY : NVLAG    ,NWLAG    ,NTLAG    ,&
            &NSPDLAG  ,NSVDLAG  ,LADVAMV  ,LSETTLS  ,L2TLFF   ,&
            &LADVF    ,LADVFW
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : NDPSFI   ,LMPHYS
USE YOMSC2   , ONLY : NFLDSLB1 ,NFLDSLB2
USE PTRSLB1  , ONLY : RPARSL1  ,MSLBUF1  ,MSLB1U9  ,MSLB1V9  ,&
            &MSLB1T9  ,MSLB1Q9  ,MSLB1O39 ,MSLB1L9  ,&
            &MSLB1I9  ,MSLB1A9  ,MSLB1SV9 ,MSLB1PD9 ,MSLB1VD9 ,&
            &MSLB1Y9  ,MSLB1UR0 ,MSLB1VR0 ,MSLB1WR0 ,MSLB1UR9 ,&
            &MSLB1VR9 ,MSLB1U0  ,MSLB1V0  ,&
            &MSLB1T0  ,MSLB1PD0 ,MSLB1VD0 ,MSLB1C9  ,&
            &MSLB1SP9 ,MSLB1C0  ,&
! === begin of obsolete SLNI3TL scheme ========================================
            &MSLB1UZ9 ,MSLB1VZ9 ,&
            &MSLB1TZ9 ,MSLB1QZ9 ,MSLB1O3Z9,MSLB1LZ9 ,MSLB1IZ9 ,&
            &MSLB1AZ9 ,MSLB1SVZ9,MSLB1UZ0 ,MSLB1VZ0 ,MSLB1TZ0 ,&
            &MSLB1QZ0 ,MSLB1O3Z0,MSLB1LZ0 ,MSLB1IZ0 ,MSLB1AZ0 ,&
            &MSLB1SVZ0, &
! ===  end  of obsolete SLNI3TL scheme ========================================
            &MSLB1UP9 ,MSLB1VP9 ,MSLB1TP9 ,MSLB1QP9 ,MSLB1O3P9,&
            &MSLB1LP9 ,MSLB1IP9 ,MSLB1AP9 ,&
            &MSLB1U95 ,MSLB1V95 ,MSLB1T95 ,MSLB1Q95 ,MSLB1O395,&
            &MSLB1C95 ,MSLB1U05 ,&
            &MSLB1V05 ,MSLB1T05 ,MSLB1C05 ,MSLB1SP95,&
            &MSLB1UR05,MSLB1VR05,MSLB1WR05,MSLB1UR95,&
            &MSLB1VR95,MSLB1RSSA9
USE PTRSLB2  , ONLY : MSLBUF2  ,MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,&
            &MSLB2Q1  ,MSLB2O31 ,MSLB2L1  ,MSLB2I1  ,MSLB2A1  ,&
            &MSLB2PD1 ,MSLB2VD1 ,MSLB2Y1  ,MSLB2SV1 ,MSLB2SP1 ,&
            &MSLB2U0  ,MSLB2V0  ,MSLB2T0  ,MSLB2SP0 ,MSLB2U9  ,&
            &MSLB2V9  ,MSLB2T9  ,MSLB2Q9  ,MSLB2O39 ,MSLB2L9  ,&
            &MSLB2I9  ,MSLB2A9  ,&
            &MSLB2SP9 ,MSLB2USI ,MSLB2VSI ,MSLB2TSI ,MSLB2PDSI,&
            &MSLB2VDSI,MSLB2SPSI,MSLB2VVEL,MSLB2URL ,MSLB2VRL ,&
            &MSLB2WRL ,MSLB2U15 ,MSLB2V15 ,&
            &MSLB2URL5,MSLB2VRL5,MSLB2WRL5,MSLB2VCVWEI

#ifdef DOC

!**** *SUSLB   - Setup relative pointers for semi-lagrangian buffers

!     Purpose.
!     --------
!           Initialize PTRSLB1 and PTRSLB2, modules that contain
!           the relative pointers for the semi-lagrangian buffers.
!           These are used in CPG and CPGLAG to compute the absolute
!           pointers required. Also computes the parities needed for
!           the extension of semi-lagrangian buffer 1 over the poles.
!           Compute total number of fields in semi-lagrangian buffers.

!**   Interface.
!     ----------
!        *CALL* *SUSLB*

!        Explicit arguments : none
!        --------------------

!        Implicit arguments :
!        --------------------
!        modules PTRSLB1, PTRSLB2

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      None
!      Is called by SUSC2.

!     Reference.
!     ----------

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-08-01
!        Modifications:
!        K. Yessad: 18/12/1992. Non interpolating vertical scheme.
!        M.Hamrud : 93-06-01   ( Supress some fields from non-interpolating
!                               vertical scheme)
!        Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!        C.Temperton: 93-12-20 interpolation at mid-point for
!                                semi-Lagrangian moisture equation
!        M.Hortal: 94-03-23 interpolation at mid-point for
!                                semi-Lagrangian momentum equations
!        C.Temperton: 94-05-17 spectral RT option
!        Modified 93-11-10 by R. EL Khatib (Non hydrostatic variables)
!        M. Tolstykh: 94-10-17 CUD-5 interpolation
!        Modified JAN 1995 by K. YESSAD:
!            - corrections for computation of NBFLDA.
!            - remove useless quantities NBFLDO and NBFLDM.
!            - definitions of local pointers for CUD-5 derivatives.
!            - correction of computation of RPARSL1 for CUD-5 derivatives,
!              especially for new variables (liquid water, ice, cloudiness),
!              and configurations NVLAG=3, NWLAG=3, NTLAG=3.
!            - Simplification of treatment of NVLAG=2 formulation of
!              2D shallow-water continuity equation.
!        K. YESSAD (OCTOBER 1995):
!            - Add pointers for accurate 2TL SL scheme and second-order
!              decentering for 2TL SL scheme.
!            - Rewriting according to F90 norms.
!        A. Untch: 96-03 grid-point prognostic ozone 
!        K. YESSAD and R. BUBNOVA (MAY 1996): non-hydrostatic SL scheme.
!        C.Temperton: 97-05-14: NVLAG=3 and NWLAG=3 for SWE model
!        E.Holm: 98-01-08 spectral ozone option included
!        C.Temperton: 98-01-19: 2TL SL scheme for SWE model
!        C.Temperton: 98-03-04: Repair 3TL semi-Lagrangian scheme
!        Modified 98-09-01 by N. Wedi: split physics in semi-lagrangian mode
!        K. YESSAD: 98-03-20: bug corrections.
!        K. YESSAD: 98-05-07: adapt L2TLFF to LAGPHY=.F. + cleaning.
!        K. YESSAD: July 1998: some cleanings
!            - removal of SL2TL options requiring an anterior point.
!            - correction of false comments.
!            - transfer of 2D model items in new SUSLB2. 
!        C.Temperton: 99-08-23: Pointers for TL/AD of semi-Lagrangian;
!                               allow LSPO3+LSLAG.
!        K. YESSAD: 98-12-04: New option 'lradvtoro'.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        C.Temperton: 00-02-07: MSLB1SP0 (& SP05) removed if NVLAG=3        
!        C.Temperton: 00-02-08: MSLB1C0 included for SL TL/AD               
!         (for improved vectorization in the "update loop" in LARCINAD)
!        C.Temperton: 00-02-14: LSLAG and NCONF=601       
!        C.Temperton: 00-10-10: LSLAG and NCONF=801       
!        Modified 01-06-26 by K. YESSAD:
!         - cleanings (remove useless variables),
!           update or correct some comments, especially in the context of the
!           introduction of thin layer hypothesis relaxation ("(a/rs)*winds"
!           are interpolated and no longer winds if lvercor=true).
!         - relaxation of thin layer hypothesis.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!     ------------------------------------------------------------------

#endif

IMPLICIT NONE


! LOCAL INTEGER:
! === Remark: I[X]Z9 used only if (obsolete) SLNI3TL scheme ===
INTEGER_M :: IA9
INTEGER_M :: IAP9
INTEGER_M :: IAZ9
INTEGER_M :: IC0
INTEGER_M :: IC9
INTEGER_M :: IFLDSLB1
INTEGER_M :: IFLDSLB2
INTEGER_M :: II9
INTEGER_M :: IIP9
INTEGER_M :: IIZ9
INTEGER_M :: IL9
INTEGER_M :: ILP9
INTEGER_M :: ILVP2
INTEGER_M :: ILZ9
INTEGER_M :: IO39
INTEGER_M :: IO3P9
INTEGER_M :: IO3Z9
INTEGER_M :: IPD0
INTEGER_M :: IPD9
INTEGER_M :: IPTE
INTEGER_M :: IPTR2
INTEGER_M :: IPTX
INTEGER_M :: IQ9
INTEGER_M :: IQP9
INTEGER_M :: IQZ9
INTEGER_M :: IRSSA9
INTEGER_M :: ISP9
INTEGER_M :: ISV9
INTEGER_M :: ISVZ9
INTEGER_M :: IT0
INTEGER_M :: IT9
INTEGER_M :: ITP9
INTEGER_M :: ITZ9
INTEGER_M :: IU
INTEGER_M :: IU0
INTEGER_M :: IU9
INTEGER_M :: IUP9
INTEGER_M :: IUR0
INTEGER_M :: IUR9
INTEGER_M :: IUZ9
INTEGER_M :: IV0
INTEGER_M :: IV9
INTEGER_M :: IVD0
INTEGER_M :: IVD9
INTEGER_M :: IVP9
INTEGER_M :: IVR0
INTEGER_M :: IVR9
INTEGER_M :: IVZ9
INTEGER_M :: IWR0
INTEGER_M :: IY9
INTEGER_M :: JF
INTEGER_M :: JVAR
INTEGER_M :: IU95
INTEGER_M :: IV95
INTEGER_M :: IT95
INTEGER_M :: IQ95
INTEGER_M :: IO395
INTEGER_M :: IC95
INTEGER_M :: IU05
INTEGER_M :: IV05
INTEGER_M :: IT05
INTEGER_M :: IC05
INTEGER_M :: ISP95
INTEGER_M :: IUR05
INTEGER_M :: IVR05
INTEGER_M :: IWR05
INTEGER_M :: IUR95
INTEGER_M :: IVR95

! LOCAL LOGICAL:
LOGICAL :: LL2TLFF1
LOGICAL :: LLP


!     ------------------------------------------------------------------

!*    1.   COMPUTE RELATIVE POINTERS FOR SEMILAGRANGIAN BUFFERS.
!          -----------------------------------------------------

LL2TLFF1=L2TLFF.AND.(LMPHYS.OR.LEPHYS).AND.(.NOT.LAGPHY)
LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT
IF (LLP) WRITE (IU,*)
IF (LLP) WRITE (IU,'(A,/)') ' SUSLB PRINTOUT : POINTERS,NFIELDS'

!*       1.1  COMPUTE POINTERS FOR SLBUF2

!*       Preliminary set pointers to value for undefined/unused fields

MSLBUF2  =NUNDEFLD
MSLB2U1  =NUNDEFLD
MSLB2V1  =NUNDEFLD
MSLB2T1  =NUNDEFLD
MSLB2Q1  =NUNDEFLD
MSLB2O31 =NUNDEFLD
MSLB2L1  =NUNDEFLD
MSLB2I1  =NUNDEFLD
MSLB2A1  =NUNDEFLD
MSLB2PD1 =NUNDEFLD
MSLB2VD1 =NUNDEFLD
MSLB2Y1  =NUNDEFLD
MSLB2SV1 =NUNDEFLD
MSLB2SP1 =NUNDEFLD
MSLB2U0  =NUNDEFLD
MSLB2V0  =NUNDEFLD
MSLB2T0  =NUNDEFLD
MSLB2SP0 =NUNDEFLD
MSLB2U9  =NUNDEFLD
MSLB2V9  =NUNDEFLD
MSLB2T9  =NUNDEFLD
MSLB2Q9  =NUNDEFLD
MSLB2O39 =NUNDEFLD
MSLB2L9  =NUNDEFLD
MSLB2I9  =NUNDEFLD
MSLB2A9  =NUNDEFLD
MSLB2SP9 =NUNDEFLD
MSLB2USI =NUNDEFLD
MSLB2VSI =NUNDEFLD
MSLB2TSI =NUNDEFLD
MSLB2PDSI=NUNDEFLD
MSLB2VDSI=NUNDEFLD
MSLB2SPSI=NUNDEFLD
MSLB2VVEL=NUNDEFLD
MSLB2URL =NUNDEFLD
MSLB2VRL =NUNDEFLD
MSLB2WRL =NUNDEFLD
MSLB2U15 =NUNDEFLD
MSLB2V15 =NUNDEFLD
MSLB2URL5=NUNDEFLD
MSLB2VRL5=NUNDEFLD
MSLB2WRL5=NUNDEFLD
MSLB2VCVWEI=NUNDEFLD

!*       Definite computation of pointers.

IF (LLP) WRITE (IU,'(A)') ' 1) BUFFER SLBUF2:'
IPTX    = 1
MSLBUF2 = IPTX
MSLB2U1 = IPTX
IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2U1   = ',IPTX,NFLEVG
IPTX    = IPTX + NFLEVG
MSLB2V1 = IPTX
IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2V1   = ',IPTX,NFLEVG
IPTX    = IPTX + NFLEVG
MSLB2T1 = IPTX
IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2T1   = ',IPTX,NFLEVG
IPTX    = IPTX + NFLEVG
MSLB2Q1 = IPTX
IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2Q1   = ',IPTX,NFLEVG
IPTX    = IPTX + NFLEVG
IF(LSPO3.OR.LGPO3) THEN
  MSLB2O31 = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2O31   = ',IPTX,NFLEVG
  IPTX    = IPTX + NFLEVG
ENDIF
IF(LSPL.OR.LGPL) THEN
  MSLB2L1 = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2L1   = ',IPTX,NFLEVG
  IPTX    = IPTX + NFLEVG
ENDIF
IF(LSPI.OR.LGPI) THEN
  MSLB2I1 = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2I1   = ',IPTX,NFLEVG
  IPTX    = IPTX + NFLEVG
ENDIF
IF(LSPA.OR.LGPA) THEN
  MSLB2A1 = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2A1   = ',IPTX,NFLEVG
  IPTX    = IPTX + NFLEVG
ENDIF
IF(LNHDYN) THEN
  MSLB2PD1  = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2PD1  = ',IPTX,NFLEVG
  IPTX      = IPTX + NFLEVG
  MSLB2VD1  = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2VD1  = ',IPTX,NFLEVG
  IPTX      = IPTX + NFLEVG
  MSLB2Y1   = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2Y1   = ',IPTX,NFLEVG
  IPTX      = IPTX + NFLEVG
  MSLB2PDSI = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2PDSI = ',IPTX,NFLEVG
  IPTX      = IPTX + NFLEVG
  MSLB2VDSI = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2VDSI = ',IPTX,NFLEVG
  IPTX      = IPTX + NFLEVG
ENDIF
IF(NFPASS /= 0) THEN
  MSLB2SV1  = IPTX
  IF (LLP)WRITE(IU,'(1X,A12,2I4)') 'MSLB2SV1  = ' ,IPTX,NFLEVG*NFPASS
  IPTX      = IPTX + NFLEVG*NFPASS
ENDIF
MSLB2SP1  = IPTX
IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2SP1  = ',IPTX,1
IPTX      = IPTX + 1
MSLB2USI  = IPTX
IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2USI  = ',IPTX,NFLEVG
IPTX      = IPTX + NFLEVG
MSLB2VSI  = IPTX
IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2VSI  = ',IPTX,NFLEVG
IPTX      = IPTX + NFLEVG
MSLB2TSI  = IPTX
IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2TSI  = ',IPTX,NFLEVG
IPTX      = IPTX + NFLEVG
MSLB2SPSI = IPTX
IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2SPSI = ',IPTX,1
IPTX      = IPTX + 1
MSLB2VVEL = IPTX
IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2VVEL = ',IPTX,NFLEVG
IPTX      = IPTX + NFLEVG
MSLB2URL = IPTX
IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2URL  = ',IPTX,NFLEVG
IPTX    = IPTX + NFLEVG
MSLB2VRL = IPTX
IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2VRL  = ',IPTX,NFLEVG
IPTX    = IPTX + NFLEVG
MSLB2WRL = IPTX
IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2WRL  = ',IPTX,NFLEVG
IPTX    = IPTX + NFLEVG
IF(LSPRT) THEN
  MSLB2T0 = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2T0   = ',IPTX,NFLEVG
  IPTX    = IPTX + NFLEVG
ENDIF
IPTE      = IPTX
IPTR2     = IPTX

IF(LSLAG.OR.LSPRT) THEN
  MSLB2U0 = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2U0   = ',IPTX,NFLEVG
  IPTX    = IPTX + NFLEVG
  MSLB2V0 = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2V0   = ',IPTX,NFLEVG
  IPTX    = IPTX + NFLEVG
  IF(.NOT.LSPRT) THEN
    MSLB2T0 = IPTX
    IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2T0   = ',IPTX,NFLEVG
    IPTX    = IPTX + NFLEVG
  ENDIF
  MSLB2SP0 = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2SP0  = ',IPTX,1
  IPTX     = IPTX + 1
  IPTR2    = IPTX
ENDIF

!*    NOTE HERE THE IMPLICIT EQUIVALENCING

IF(LAGPHY) THEN
  IPTX    = IPTE
  MSLB2U9 = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2U9   = ',IPTX,NFLEVG
  IPTX    = IPTX + NFLEVG
  MSLB2V9 = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2V9   = ',IPTX,NFLEVG
  IPTX    = IPTX + NFLEVG
  MSLB2T9 = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2T9   = ',IPTX,NFLEVG
  IPTX    = IPTX + NFLEVG
  MSLB2Q9 = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2Q9   = ',IPTX,NFLEVG
  IPTX    = IPTX + NFLEVG
  IF(LSPO3.OR.LGPO3) THEN
    MSLB2O39 = IPTX
    IF (LLP)WRITE(IU,'(1X,A12,2I4)') 'MSLB2O39   = ',IPTX,NFLEVG
    IPTX    = IPTX + NFLEVG
  ENDIF
  IF(LSPL.OR.LGPL) THEN
    MSLB2L9 = IPTX
    IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2L9   = ',IPTX,NFLEVG
    IPTX    = IPTX + NFLEVG
  ENDIF
  IF(LSPI.OR.LGPI) THEN
    MSLB2I9 = IPTX
    IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2I9   = ',IPTX,NFLEVG
    IPTX    = IPTX + NFLEVG
  ENDIF
  IF(LSPA.OR.LGPA) THEN
    MSLB2A9 = IPTX
    IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2A9   = ',IPTX,NFLEVG
    IPTX    = IPTX + NFLEVG
  ENDIF
  MSLB2SP9 = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2SP9  = ',IPTX,1
  IPTX     = IPTX + 1
  IPTR2    = MAX(IPTX,IPTR2)
ENDIF

IF (LSLAG.AND.(NCONF == 131.OR.NCONF == 401.&
 &OR.NCONF == 501.OR.NCONF == 601.OR.NCONF == 801)) THEN
  IPTX    = IPTR2
  IF (LADVF.AND.L2TLFF) THEN
    MSLB2U15 = IPTX
    IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2U15  = ',IPTX,NFLEVG
    IPTX    = IPTX + NFLEVG
    MSLB2V15 = IPTX
    IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2V15  = ',IPTX,NFLEVG
    IPTX    = IPTX + NFLEVG
  ENDIF
  MSLB2URL5 = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2URL5 = ',IPTX,NFLEVG
  IPTX    = IPTX + NFLEVG
  MSLB2VRL5 = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2VRL5 = ',IPTX,NFLEVG
  IPTX    = IPTX + NFLEVG
  MSLB2WRL5 = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2WRL5 = ',IPTX,NFLEVG
  IPTX    = IPTX + NFLEVG
  IPTR2   = IPTX
ENDIF

IF (LVERCOR.AND.LSLAG) THEN
  MSLB2VCVWEI = IPTX
  IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2VCVWEI=',IPTX,NFLEVG
  IPTX    = IPTX + NFLEVG
  IPTR2    = MAX(IPTX,IPTR2)
ENDIF

IFLDSLB2 = IPTR2-1
NFLDSLB2 = IFLDSLB2

!*       1.2  COMPUTE POINTERS FOR SLBUF1

!*       Preliminary set pointers to value for undefined/unused fields

MSLBUF1  =NUNDEFLD
MSLB1U9  =NUNDEFLD
MSLB1V9  =NUNDEFLD
MSLB1T9  =NUNDEFLD
MSLB1Q9  =NUNDEFLD
MSLB1O39 =NUNDEFLD
MSLB1L9  =NUNDEFLD
MSLB1I9  =NUNDEFLD
MSLB1A9  =NUNDEFLD
MSLB1SV9 =NUNDEFLD
MSLB1PD9 =NUNDEFLD
MSLB1VD9 =NUNDEFLD
MSLB1Y9  =NUNDEFLD
MSLB1RSSA9=NUNDEFLD
MSLB1UR0 =NUNDEFLD
MSLB1VR0 =NUNDEFLD
MSLB1WR0 =NUNDEFLD
MSLB1UR9 =NUNDEFLD
MSLB1VR9 =NUNDEFLD
MSLB1U0  =NUNDEFLD
MSLB1V0  =NUNDEFLD
MSLB1T0  =NUNDEFLD
MSLB1PD0 =NUNDEFLD
MSLB1VD0 =NUNDEFLD
MSLB1C9  =NUNDEFLD
MSLB1SP9 =NUNDEFLD
MSLB1C0  =NUNDEFLD
! === begin of obsolete SLNI3TL scheme ========================================
MSLB1UZ9 =NUNDEFLD
MSLB1VZ9 =NUNDEFLD
MSLB1TZ9 =NUNDEFLD
MSLB1QZ9 =NUNDEFLD
MSLB1O3Z9=NUNDEFLD
MSLB1LZ9 =NUNDEFLD
MSLB1IZ9 =NUNDEFLD
MSLB1AZ9 =NUNDEFLD
MSLB1SVZ9=NUNDEFLD
MSLB1UZ0 =NUNDEFLD
MSLB1VZ0 =NUNDEFLD
MSLB1TZ0 =NUNDEFLD
MSLB1QZ0 =NUNDEFLD
MSLB1O3Z0=NUNDEFLD
MSLB1LZ0 =NUNDEFLD
MSLB1IZ0 =NUNDEFLD
MSLB1AZ0 =NUNDEFLD
MSLB1SVZ0=NUNDEFLD
! ===  end  of obsolete SLNI3TL scheme ========================================
MSLB1U95 =NUNDEFLD
MSLB1V95 =NUNDEFLD
MSLB1T95 =NUNDEFLD
MSLB1Q95 =NUNDEFLD
MSLB1O395=NUNDEFLD
MSLB1C95 =NUNDEFLD
MSLB1U05 =NUNDEFLD
MSLB1V05 =NUNDEFLD
MSLB1T05 =NUNDEFLD
MSLB1C05 =NUNDEFLD
MSLB1SP95=NUNDEFLD
MSLB1UR05=NUNDEFLD
MSLB1VR05=NUNDEFLD
MSLB1WR05=NUNDEFLD
MSLB1UR95=NUNDEFLD
MSLB1VR95=NUNDEFLD
MSLB1AP9 =NUNDEFLD
MSLB1IP9 =NUNDEFLD
MSLB1LP9 =NUNDEFLD
MSLB1UP9 =NUNDEFLD
MSLB1VP9 =NUNDEFLD
MSLB1TP9 =NUNDEFLD
MSLB1QP9 =NUNDEFLD
MSLB1O3P9=NUNDEFLD

!*       Definite computation of pointers.

IF(LSLAG) THEN

  IF (LLP) WRITE (IU,*)
  IF (LLP) WRITE (IU,'(A)') ' 2) BUFFER SLBUF1:'

  ILVP2   = NFLEVG+2
  IPTX    = 1
  MSLBUF1 = IPTX

!        * Buffers for high order interpolations,
!          for terms other than vertical residual advections.

  IF (LL2TLFF1) THEN
    MSLB1UR9 = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1UR9    = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
    MSLB1VR9 = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1VR9    = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
  ENDIF
  MSLB1U9  = IPTX
  IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1U9     = ',IPTX,ILVP2
  IPTX     = IPTX + ILVP2
  MSLB1V9  = IPTX
  IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1V9     = ',IPTX,ILVP2
  IPTX     = IPTX + ILVP2
  MSLB1T9  = IPTX
  IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1T9     = ',IPTX,ILVP2
  IPTX     = IPTX + ILVP2
  MSLB1Q9  = IPTX
  IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1Q9     = ',IPTX,ILVP2
  IPTX     = IPTX + ILVP2
  IF(LSPO3.OR.LGPO3) THEN
    MSLB1O39 = IPTX
    IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1O39     = ',IPTX,ILVP2
    IPTX    = IPTX + ILVP2
  ENDIF
  IF(LADVAMV) THEN
    IF(LSPL.OR.LGPL) THEN
      MSLB1L9 = IPTX
      IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1L9     = ',IPTX,ILVP2
      IPTX    = IPTX + ILVP2
    ENDIF
    IF(LSPI.OR.LGPI) THEN
      MSLB1I9 = IPTX
      IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1I9     = ',IPTX,ILVP2
      IPTX    = IPTX + ILVP2
    ENDIF
    IF(LSPA.OR.LGPA) THEN
      MSLB1A9 = IPTX
      IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1A9     = ',IPTX,ILVP2
      IPTX    = IPTX + ILVP2
    ENDIF
  ENDIF
  MSLB1SP9 = IPTX
  IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1SP9    = ',IPTX,1
  IPTX     = IPTX + 1
  IF (NVLAG == 2) THEN
    MSLB1C9  = IPTX
    IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1C9     = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
  ENDIF
  IF (NFPASS /= 0) THEN
    MSLB1SV9 = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1SV9    = ',IPTX,ILVP2*NFPASS
    IPTX     = IPTX + ILVP2*NFPASS
  ENDIF
  IF (LNHDYN) THEN
    MSLB1VD9 = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1VD9    = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
    MSLB1PD9 = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1PD9    = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
    MSLB1Y9  = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1Y9     = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
  ENDIF
  IF (LVERCOR.AND.LADVFW) THEN
    MSLB1RSSA9 = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1RSSA9  = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
  ENDIF

!        * Buffers for residual vertical advections.
!          Put first high-order interpolated quantities, then
!          linearly interpolated quantities.

! === begin of obsolete SLNI3TL scheme ======================================== 

  IF (LVENIN) THEN
!   --- High order interpolations ---
    IF (NWLAG == 2) THEN
      MSLB1UZ9 = IPTX
      IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1UZ9    = ',IPTX,ILVP2
      MSLB1UZ0 = IPTX +1
      IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1UZ0    = ',IPTX+1,NFLEVG
      IPTX     = IPTX + ILVP2
      MSLB1VZ9 = IPTX
      IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1VZ9    = ',IPTX,ILVP2
      MSLB1VZ0 = IPTX +1
      IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1VZ0    = ',IPTX+1,NFLEVG
      IPTX     = IPTX + ILVP2
    ENDIF
    IF (NTLAG == 2) THEN
      MSLB1TZ9 = IPTX
      IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1TZ9    = ',IPTX,ILVP2
      MSLB1TZ0 = IPTX +1
      IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1TZ0    = ',IPTX+1,NFLEVG
      IPTX     = IPTX + ILVP2
    ENDIF
    MSLB1QZ9 = IPTX
    IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1QZ9    = ',IPTX,ILVP2
    MSLB1QZ0 = IPTX +1
    IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1QZ0    = ',IPTX+1,NFLEVG
    IPTX     = IPTX + ILVP2
    IF(LSPO3.OR.LGPO3) THEN
      MSLB1O3Z9= IPTX
      IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1O3Z9    = ',IPTX,ILVP2
      MSLB1O3Z0 = IPTX +1
      IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1O3Z0    = ',IPTX+1,NFLEVG
      IPTX    = IPTX + ILVP2
    ENDIF
    IF(LADVAMV) THEN
      IF(LSPL.OR.LGPL) THEN
        MSLB1LZ9= IPTX
        IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1LZ9    = ',IPTX,ILVP2
        MSLB1LZ0 = IPTX +1
        IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1LZ0    = ',IPTX+1,NFLEVG
        IPTX    = IPTX + ILVP2
      ENDIF
      IF(LSPI.OR.LGPI) THEN
        MSLB1IZ9= IPTX
        IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1IZ9    = ',IPTX,ILVP2
        MSLB1IZ0 = IPTX +1
        IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1IZ0    = ',IPTX+1,NFLEVG
        IPTX    = IPTX + ILVP2
      ENDIF
      IF(LSPA.OR.LGPA) THEN
        MSLB1AZ9= IPTX
        IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1AZ9    = ',IPTX,ILVP2
        MSLB1AZ0 = IPTX +1
        IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1AZ0    = ',IPTX+1,NFLEVG
        IPTX    = IPTX + ILVP2
      ENDIF
    ENDIF
    IF (NFPASS /= 0) THEN
      MSLB1SVZ9= IPTX
      IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1SVZ9   = ',IPTX,ILVP2*NFPASS
      MSLB1SVZ0= IPTX + 1
      IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1SVZ0   = ',IPTX+1 &
       &,NFLEVG+ILVP2*(NFPASS-1)
      IPTX     = IPTX + ILVP2*NFPASS
    ENDIF
!   --- Linear interpolations ---
    IF (NWLAG /= 2) THEN
      MSLB1UZ9 = IPTX
      IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1UZ9    = ',IPTX,ILVP2
      MSLB1UZ0 = IPTX +1
      IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1UZ0    = ',IPTX+1,NFLEVG
      IPTX     = IPTX + ILVP2
      MSLB1VZ9 = IPTX
      IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1VZ9    = ',IPTX,ILVP2
      MSLB1VZ0 = IPTX +1
      IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1VZ0    = ',IPTX+1,NFLEVG
      IPTX     = IPTX + ILVP2
    ENDIF
    IF (NTLAG /= 2) THEN
      MSLB1TZ9 = IPTX
      IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1TZ9    = ',IPTX,ILVP2
      MSLB1TZ0 = IPTX +1
      IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1TZ0    = ',IPTX+1,NFLEVG
      IPTX     = IPTX + ILVP2
    ENDIF
  ENDIF

! ===  end  of obsolete SLNI3TL scheme ========================================

!        * Buffers for linear interpolations (derivatives are useless),
!          for terms other than vertical residual advections
!          and split physics.

  MSLB1UR0 = IPTX
  IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1UR0    = ',IPTX,ILVP2
  IPTX     = IPTX + ILVP2
  MSLB1VR0 = IPTX
  IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1VR0    = ',IPTX,ILVP2
  IPTX     = IPTX + ILVP2
  MSLB1WR0 = IPTX
  IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1WR0    = ',IPTX,ILVP2
  IPTX     = IPTX + ILVP2
  IF (NWLAG == 3.OR.NWLAG == 4) THEN
    MSLB1U0  = IPTX
    IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1U0     = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
    MSLB1V0  = IPTX
    IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1V0     = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
  ENDIF
  IF (NTLAG == 3.OR.NTLAG == 4) THEN
    MSLB1T0  = IPTX
    IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1T0     = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
  ENDIF
  IF (NVLAG == 2.OR.NVLAG == 3.OR.NVLAG == 4) THEN
    MSLB1C9  = IPTX
    IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1C9     = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
  ENDIF
! For improved vectorization in SL TL/AD applications:
  IF (NCONF == 131.OR.NCONF == 401.OR.NCONF == 501.OR.NCONF == 601&
   &.OR.NCONF == 801) THEN
    MSLB1C0  = IPTX
    IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1C0     = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
  ENDIF
  IF (LNHDYN) THEN
    IF (NSVDLAG == 3.OR.NSVDLAG == 4) THEN
      MSLB1VD0  = IPTX
      IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1VD0   = ',IPTX,ILVP2
      IPTX     = IPTX + ILVP2
    ENDIF
    IF (NSPDLAG == 3.OR.NSPDLAG == 4) THEN
      MSLB1PD0  = IPTX
      IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1PD0   = ',IPTX,ILVP2
      IPTX     = IPTX + ILVP2
    ENDIF
  ENDIF

!        * Buffers for linear interpolations (derivatives are useless),
!          for terms used in split physics.

  IF( LSLPHY ) THEN
    MSLB1UP9  = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1UP9     = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
    MSLB1VP9  = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1VP9     = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
    MSLB1TP9  = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1TP9     = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
    MSLB1QP9  = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1QP9     = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
    IF(LSPO3.OR.LGPO3) THEN
      MSLB1O3P9 = IPTX
      IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1O3P9     = ',IPTX,ILVP2
      IPTX    = IPTX + ILVP2
    ENDIF
    IF(LADVAMV) THEN
      IF(LSPL.OR.LGPL) THEN
        MSLB1LP9 = IPTX
        IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1LP9     = ',IPTX,ILVP2
        IPTX    = IPTX + ILVP2
      ENDIF
      IF(LSPI.OR.LGPI) THEN
        MSLB1IP9 = IPTX
        IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1IP9     = ',IPTX,ILVP2
        IPTX    = IPTX + ILVP2
      ENDIF
      IF(LSPA.OR.LGPA) THEN
        MSLB1AP9 = IPTX
        IF (LLP)WRITE(IU,'(1X,A14,2I4)') 'MSLB1AP9     = ',IPTX,ILVP2
        IPTX    = IPTX + ILVP2
      ENDIF
    ENDIF
  ENDIF

! Buffers used in tangent-linear/adjoint of semi-Lagrangian

  IF (NCONF == 131.OR.NCONF == 401.OR.NCONF == 501.OR.NCONF == 601&
   &.OR.NCONF == 801) THEN

    MSLB1U95 = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1U95    = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
    MSLB1V95 = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1V95    = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
    MSLB1T95 = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1T95    = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
    MSLB1Q95 = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1Q95    = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
    IF (LSPO3.OR.LGPO3) THEN
      MSLB1O395 = IPTX
      IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1O395   = ',IPTX,ILVP2
      IPTX     = IPTX + ILVP2
    ENDIF
    MSLB1U05 = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1U05    = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
    MSLB1V05 = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1V05    = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
    MSLB1T05 = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1T05    = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
    IF (NVLAG == 2.OR.NVLAG == 3.OR.NVLAG == 4) THEN
      MSLB1C95 = IPTX
      IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1C95    = ',IPTX,ILVP2
      IPTX     = IPTX + ILVP2
      MSLB1C05 = IPTX
      IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1C05    = ',IPTX,ILVP2
      IPTX     = IPTX + ILVP2
    ENDIF
    MSLB1SP95 = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1SP95   = ',IPTX,1
    IPTX     = IPTX + 1
    MSLB1UR05 = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1UR05   = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
    MSLB1VR05 = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1VR05   = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
    MSLB1WR05 = IPTX
    IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1WR05   = ',IPTX,ILVP2
    IPTX     = IPTX + ILVP2
    IF (LL2TLFF1) THEN
      MSLB1UR95 = IPTX
      IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1UR95   = ',IPTX,ILVP2
      IPTX     = IPTX + ILVP2
      MSLB1VR95 = IPTX
      IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1VR95   = ',IPTX,ILVP2
      IPTX     = IPTX + ILVP2
    ENDIF

  ENDIF
   

  IFLDSLB1 = IPTX - 1
  NFLDSLB1 = IFLDSLB1

ELSE

  NFLDSLB1 = 1

ENDIF

IF (LLP) WRITE (IU,*)

!     ------------------------------------------------------------------

!*    2.   COMPUTE PARITIES FOR EXTENSION OVER POLE.
!          -----------------------------------------

IF (LSLAG) THEN
  IF (ALLOCATED(RPARSL1)) DEALLOCATE(RPARSL1)
  IF(ALLOCATED(RPARSL1)) DEALLOCATE(RPARSL1) ! To make SUSLB recallable
  ALLOCATE(RPARSL1(NFLDSLB1))
  IF(LLP)WRITE(IU,9) 'RPARSL1  ',SIZE(RPARSL1),SHAPE(RPARSL1)
ENDIF
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

IF (LSLAG) THEN

!        2.11 Computation of RPARSL1 for U,V,T,PD,VD,q,ql,qi,qa equations terms.

  DO JF=1,ILVP2
    IF (LL2TLFF1) THEN
      IUR9=MSLB1UR9-1
      RPARSL1(JF+IUR9)=-_ONE_
      IVR9=MSLB1VR9-1
      RPARSL1(JF+IVR9)=-_ONE_
    ENDIF
    IU9=MSLB1U9-1
    RPARSL1(JF+IU9)=-_ONE_
    IV9=MSLB1V9-1
    RPARSL1(JF+IV9)=-_ONE_
    IT9=MSLB1T9-1
    RPARSL1(JF+IT9)=_ONE_
    IQ9=MSLB1Q9-1
    RPARSL1(JF+IQ9)=_ONE_
    IF(LSPO3.OR.LGPO3) THEN
      IO39=MSLB1O39-1
      RPARSL1(JF+IO39)=_ONE_
    ENDIF
    IF(LADVAMV) THEN
      IF(LSPL.OR.LGPL) THEN
        IL9=MSLB1L9-1
        RPARSL1(JF+IL9)=_ONE_
      ENDIF
      IF(LSPI.OR.LGPI) THEN
        II9=MSLB1I9-1
        RPARSL1(JF+II9)=_ONE_
      ENDIF
      IF(LSPA.OR.LGPA) THEN
        IA9=MSLB1A9-1
        RPARSL1(JF+IA9)=_ONE_
      ENDIF
    ENDIF
    IF (LNHDYN) THEN
      IVD9=MSLB1VD9-1
      RPARSL1(JF+IVD9)=_ONE_
      IPD9=MSLB1PD9-1
      RPARSL1(JF+IPD9)=_ONE_
      IY9=MSLB1Y9-1
      RPARSL1(JF+IY9)=_ONE_
    ENDIF
    IF (LVERCOR.AND.LADVFW) THEN
      IRSSA9=MSLB1RSSA9-1
      RPARSL1(JF+IRSSA9)=_ONE_
    ENDIF
    IUR0=MSLB1UR0-1
    RPARSL1(JF+IUR0)=-_ONE_
    IVR0=MSLB1VR0-1
    RPARSL1(JF+IVR0)=-_ONE_
    IWR0=MSLB1WR0-1
    RPARSL1(JF+IWR0)=_ONE_
    IF (NWLAG == 3.OR.NWLAG == 4) THEN
      IU0=MSLB1U0-1
      RPARSL1(JF+IU0)=-_ONE_
      IV0=MSLB1V0-1
      RPARSL1(JF+IV0)=-_ONE_
    ENDIF
    IF (NTLAG == 3.OR.NTLAG == 4) THEN
      IT0=MSLB1T0-1
      RPARSL1(JF+IT0)=_ONE_
    ENDIF
    IF (LNHDYN) THEN
      IF (NSVDLAG == 3.OR.NSVDLAG == 4) THEN
        IVD0=MSLB1VD0-1
        RPARSL1(JF+IVD0)=_ONE_
      ENDIF
      IF (NSPDLAG == 3.OR.NSPDLAG == 4) THEN
        IPD0=MSLB1PD0-1
        RPARSL1(JF+IPD0)=_ONE_
      ENDIF
    ENDIF
! === begin of obsolete SLNI3TL scheme ========================================
    IF (LVENIN) THEN
      IUZ9=MSLB1UZ9-1
      RPARSL1(JF+IUZ9)=-_ONE_
      IVZ9=MSLB1VZ9-1
      RPARSL1(JF+IVZ9)=-_ONE_
      ITZ9=MSLB1TZ9-1
      RPARSL1(JF+ITZ9)=_ONE_
      IQZ9=MSLB1QZ9-1
      RPARSL1(JF+IQZ9)=_ONE_
      IF(LGPO3) THEN
        IO3Z9=MSLB1O3Z9-1
        RPARSL1(JF+IO3Z9)=_ONE_
      ENDIF
      IF(LADVAMV) THEN
        IF(LSPL.OR.LGPL) THEN
          ILZ9=MSLB1LZ9-1
          RPARSL1(JF+ILZ9)=_ONE_
        ENDIF
        IF(LSPI.OR.LGPI) THEN
          IIZ9=MSLB1IZ9-1
          RPARSL1(JF+IIZ9)=_ONE_
        ENDIF
        IF(LSPA.OR.LGPA) THEN
          IAZ9=MSLB1AZ9-1
          RPARSL1(JF+IAZ9)=_ONE_
        ENDIF
      ENDIF
    ENDIF
! ===  end  of obsolete SLNI3TL scheme ========================================
    IF( LSLPHY ) THEN
      IUP9=MSLB1UP9-1
      RPARSL1(JF+IUP9)=-_ONE_
      IVP9=MSLB1VP9-1
      RPARSL1(JF+IVP9)=-_ONE_
      ITP9=MSLB1TP9-1
      RPARSL1(JF+ITP9)=_ONE_
      IQP9=MSLB1QP9-1
      RPARSL1(JF+IQP9)=_ONE_
      IF(LSPO3.OR.LGPO3) THEN
        IO3P9=MSLB1O3P9-1
        RPARSL1(JF+IO3P9)=_ONE_
      ENDIF
      IF(LADVAMV) THEN
        IF(LSPL.OR.LGPL) THEN
          ILP9=MSLB1LP9-1
          RPARSL1(JF+ILP9)=_ONE_
        ENDIF
        IF(LSPI.OR.LGPI) THEN
          IIP9=MSLB1IP9-1
          RPARSL1(JF+IIP9)=_ONE_
        ENDIF
        IF(LSPA.OR.LGPA) THEN
          IAP9=MSLB1AP9-1
          RPARSL1(JF+IAP9)=_ONE_
        ENDIF
      ENDIF
    ENDIF
  ENDDO

!        2.12 Computation of RPARSL1 for passive scalars equations terms.

  DO JVAR=1,NFPASS
    DO JF=1,ILVP2
      ISV9=MSLB1SV9-1+(JVAR-1)*ILVP2
      RPARSL1(JF+ISV9)=_ONE_
! === begin of obsolete SLNI3TL scheme ========================================
      IF (LVENIN) THEN
        ISVZ9=MSLB1SVZ9-1+(JVAR-1)*ILVP2
        RPARSL1(JF+ISVZ9)=_ONE_
      ENDIF
! ===  end  of obsolete SLNI3TL scheme ========================================
    ENDDO
  ENDDO

!        2.13 Computation of RPARSL1 for 3D continuity equation terms.

  DO JF=1,ILVP2
    IF (NVLAG == 2.OR.NVLAG == 3.OR.NVLAG == 4) THEN
      IC9=MSLB1C9-1
      RPARSL1(JF+IC9)=_ONE_
    ENDIF
    IF (NCONF == 131.OR.NCONF == 401.OR.NCONF == 501.OR.NCONF == 601&
     &.OR.NCONF == 801) THEN
      IC0=MSLB1C0-1
      RPARSL1(JF+IC0)=_ONE_
    ENDIF
  ENDDO

!        2.14 Computation of RPARSL1 for 2D continuity equation terms.

  ISP9=MSLB1SP9-1
  RPARSL1(1+ISP9)=_ONE_

!        2.15 Computation of RPARSL1 for TL/AD of semi-Lagrangian.

  IF (NCONF == 131.OR.NCONF == 401.OR.NCONF == 501.OR.NCONF == 601&
   &.OR.NCONF == 801) THEN

    DO JF=1,ILVP2
      IU95=MSLB1U95-1
      RPARSL1(JF+IU95)=-_ONE_
      IV95=MSLB1V95-1
      RPARSL1(JF+IV95)=-_ONE_
      IT95=MSLB1T95-1
      RPARSL1(JF+IT95)=_ONE_
      IQ95=MSLB1Q95-1
      RPARSL1(JF+IQ95)=_ONE_
      IF (LSPO3.OR.LGPO3) THEN
        IO395=MSLB1O395-1
        RPARSL1(JF+IO395)=_ONE_
      ENDIF
      IU05=MSLB1U05-1
      RPARSL1(JF+IU05)=-_ONE_
      IV05=MSLB1V05-1
      RPARSL1(JF+IV05)=-_ONE_
      IT05=MSLB1T05-1
      RPARSL1(JF+IT05)=_ONE_
      IF (NVLAG == 2.OR.NVLAG == 3.OR.NVLAG == 4) THEN
        IC05=MSLB1C05-1
        RPARSL1(JF+IC05)=_ONE_
        IC95=MSLB1C95-1
        RPARSL1(JF+IC95)=_ONE_
      ENDIF
      IUR05=MSLB1UR05-1
      RPARSL1(JF+IUR05)=-_ONE_
      IVR05=MSLB1VR05-1
      RPARSL1(JF+IVR05)=-_ONE_
      IWR05=MSLB1WR05-1
      RPARSL1(JF+IWR05)=_ONE_
      IF (LL2TLFF1) THEN
        IUR95=MSLB1UR95-1
        RPARSL1(JF+IUR95)=-_ONE_
        IVR95=MSLB1VR95-1
        RPARSL1(JF+IVR95)=-_ONE_
      ENDIF
    ENDDO

    ISP95=MSLB1SP95-1
    RPARSL1(1+ISP95)=_ONE_

  ENDIF

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUSLB
