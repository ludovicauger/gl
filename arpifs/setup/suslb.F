      SUBROUTINE SUSLB(LD2D)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,LGPO3    ,LGPL     ,
     &            LGPI     ,LGPA     ,LSPO3    ,LSPL     ,LSPI     ,
     &            LSPA
      USE YOMCT0   , ONLY : NPRINTLEV,LSLAG    ,LVENIN   ,LSPRT    ,
     &            LNHDYN   ,LCUD     ,LALLOPR  ,LTWOTL
      USE YOMDYN   , ONLY : NVLAG    ,NWLAG    ,NTLAG    ,NQLAG    ,
     &            NSPDLAG  ,NSVDLAG  ,NODEC    ,LADVAMV  ,L2TLAW   ,
     &            L2TLAT   ,LSETTLS  ,L2TLFF
      USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
      USE YOMPHY   , ONLY : NDPSFI   ,LMPHYS
      USE YOMSC2   , ONLY : NFLDSLB1 ,NFLDSLB2 ,NBFLDA
      USE PTRSLB1  , ONLY : RPARSL1  ,MSLBUF1  ,MSLB1U9  ,MSLB1V9  ,
     &            MSLB1T9  ,MSLB1Q9  ,MSLB1O39 ,MSLB1L9  ,MSLB1I9  ,
     &            MSLB1A9  ,MSLB1SV9 ,MSLB1PD9 ,MSLB1VD9 ,MSLB1Y9  ,
     &            MSLB1UR0 ,MSLB1VR0 ,MSLB1WR0 ,MSLB1UR9 ,MSLB1VR9 ,
     &            MSLB1U0  ,MSLB1V0  ,
     &            MSLB1T0  ,MSLB1Q0  ,MSLB1PD0 ,MSLB1VD0 ,MSLB1C9  ,
     &            MSLB1SP9 ,MSLB1SP0 ,MSLB1C0  ,MSLB1U99 ,MSLB1V99 ,
     &            MSLB1T99 ,MSLB1C99 ,MSLB1SP99,MSLB1UZ9 ,MSLB1VZ9 ,
     &            MSLB1TZ9 ,MSLB1QZ9 ,MSLB1O3Z9,MSLB1LZ9 ,MSLB1IZ9 ,
     &            MSLB1AZ9 ,MSLB1SVZ9,MSLB1UZ0 ,MSLB1VZ0 ,MSLB1TZ0 ,
     &            MSLB1QZ0 ,MSLB1O3Z0,MSLB1LZ0 ,MSLB1IZ0 ,MSLB1AZ0 ,
     &            MSLB1SVZ0,MSLB1URL ,MSLB1VRL ,MSLB1WRL ,MSLB1DER
      USE PTRSLB2  , ONLY : MSLBUF2  ,MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,
     &            MSLB2Q1  ,MSLB2O31 ,MSLB2L1  ,MSLB2I1  ,MSLB2A1  ,
     &            MSLB2PD1 ,MSLB2VD1 ,MSLB2Y1  ,MSLB2SV1 ,MSLB2SP1 ,
     &            MSLB2U0  ,MSLB2V0  ,MSLB2T0  ,MSLB2SP0 ,MSLB2U9  ,
     &            MSLB2V9  ,MSLB2T9  ,MSLB2Q9  ,MSLB2O39 ,MSLB2L9  ,
     &            MSLB2I9  ,MSLB2A9  ,MSLB2PD9 ,MSLB2VD9 ,MSLB2SV9 ,
     &            MSLB2SP9 ,MSLB2USI ,MSLB2VSI ,MSLB2TSI ,MSLB2PDSI,
     &            MSLB2VDSI,MSLB2SPSI,MSLB2VVEL,MSLB2URL ,MSLB2VRL ,
     &            MSLB2WRL

#ifdef DOC

!**** *SUSLB   - Setup relative pointers for semi-lagrangian buffers

!     Purpose.
!     --------
!           Initialize POMSLB1 and POMSLB2, commons that contain
!           the relative pointers for the semi-lagrangian buffers.
!           These are used in GPG and CPGLAG to compute the absolute
!           pointers required. Also computes the parities needed for
!           the extension of semi-lagrangian buffer 1 over the poles.
!           Compute total number of fields in semi-lagrngian buffers.

!**   Interface.
!     ----------
!        *CALL* *SUSLB*

!        Explicit arguments : LD2D - 2-D model
!        --------------------

!        Implicit arguments :
!        --------------------
!        COMMON POMSLB1, POMSLB2

!     Method.
!     -------
!        See documentation

!     Externals.  None.
!     ----------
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
!        K. YESSAD: 98-03-20: bug corrections.
!        K. YESSAD: 98-05-07: adapt L2TLFF to LAGPHY=.F. + cleaning.
!     ------------------------------------------------------------------

#endif
      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------

!*    1.   COMPUTE RELATIVE POINTERS FOR SEMILAGRANGIAN BUFFERS.
!          -----------------------------------------------------

      LL2TLFF1=L2TLFF.AND.(LMPHYS.OR.LEPHYS).AND.(.NOT.LAGPHY)
      LLP = NPRINTLEV.GE.1 .OR. LALLOPR
      IU = NULOUT
      IF (LLP) WRITE (IU,*)
      IF (LLP) WRITE (IU,'(A,/)') ' SUSLB PRINTOUT : POINTERS,NFIELDS'

!*       1.1  COMPUTE POINTERS FOR SLBUF2

!*       Preliminary set pointers to 1 to prevent use of unitialised variables.

      MSLBUF2  =1
      MSLB2U1  =1
      MSLB2V1  =1
      MSLB2T1  =1
      MSLB2Q1  =1
      MSLB2O31 =1
      MSLB2L1  =1
      MSLB2I1  =1
      MSLB2A1  =1
      MSLB2PD1 =1
      MSLB2VD1 =1
      MSLB2Y1  =1
      MSLB2SV1 =1
      MSLB2SP1 =1
      MSLB2U0  =1
      MSLB2V0  =1
      MSLB2T0  =1
      MSLB2SP0 =1
      MSLB2U9  =1
      MSLB2V9  =1
      MSLB2T9  =1
      MSLB2Q9  =1
      MSLB2O39 =1
      MSLB2L9  =1
      MSLB2I9  =1
      MSLB2A9  =1
      MSLB2PD9 =1
      MSLB2VD9 =1
      MSLB2SV9 =1
      MSLB2SP9 =1
      MSLB2USI =1
      MSLB2VSI =1
      MSLB2TSI =1
      MSLB2PDSI=1
      MSLB2VDSI=1
      MSLB2SPSI=1
      MSLB2VVEL=1
      MSLB2URL =1
      MSLB2VRL =1
      MSLB2WRL =1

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
      IF (LD2D) THEN
        MSLB2SP1  = IPTX
        IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2SP1  = ',IPTX,1
        IPTX      = IPTX + 1
        MSLB2USI  = IPTX
        IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2USI  = ',IPTX,1
        IPTX      = IPTX + 1
        MSLB2VSI  = IPTX
        IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2VSI  = ',IPTX,1
        IPTX      = IPTX + 1
        MSLB2URL  = IPTX
        IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2URL  = ',IPTX,1
        IPTX      = IPTX + 1
        MSLB2VRL  = IPTX
        IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2VRL  = ',IPTX,1
        IPTX      = IPTX + 1
      ENDIF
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
      IF(NFPASS.NE.0) THEN
        MSLB2SV1  = IPTX
        IF (LLP)
     &   WRITE(IU,'(1X,A12,2I4)') 'MSLB2SV1  = ' ,IPTX,NFLEVG*NFPASS
        IPTX      = IPTX + NFLEVG*NFPASS
      ENDIF
      IF (.NOT.LD2D) THEN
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
        IF(LNHDYN) THEN
          MSLB2PD9 = IPTX
          IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2PD9  = ',IPTX,NFLEVG
          IPTX     = IPTX + NFLEVG
          MSLB2VD9 = IPTX
          IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2VD9  = ',IPTX,NFLEVG
          IPTX     = IPTX + NFLEVG
        ENDIF
        MSLB2SP9 = IPTX
        IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2SP9  = ',IPTX,1
        IPTX     = IPTX + 1
        MSLB2SV9 = -99999
        IPTR2    = MAX(IPTX,IPTR2)
      ENDIF

      IFLDSLB2 = IPTR2-1
      IF(LD2D) THEN
        NFLDSLB2=7
      ELSE
        NFLDSLB2 = IFLDSLB2
      ENDIF

!*       1.2  COMPUTE POINTERS FOR SLBUF1

!*       Preliminary set pointers to 1 to prevent use of unitialised variables.

      MSLBUF1  =1
      MSLB1U9  =1
      MSLB1V9  =1
      MSLB1T9  =1
      MSLB1Q9  =1
      MSLB1O39 =1
      MSLB1L9  =1
      MSLB1I9  =1
      MSLB1A9  =1
      MSLB1SV9 =1
      MSLB1PD9 =1
      MSLB1VD9 =1
      MSLB1Y9  =1
      MSLB1UR0 =1
      MSLB1VR0 =1
      MSLB1WR0 =1
      MSLB1UR9 =1
      MSLB1VR9 =1
      MSLB1U0  =1
      MSLB1V0  =1
      MSLB1T0  =1
      MSLB1Q0  =1
      MSLB1PD0 =1
      MSLB1VD0 =1
      MSLB1C9  =1
      MSLB1SP9 =1
      MSLB1SP0 =1
      MSLB1C0  =1
      MSLB1U99 =1
      MSLB1V99 =1
      MSLB1T99 =1
      MSLB1C99 =1
      MSLB1SP99=1
      MSLB1UZ9 =1
      MSLB1VZ9 =1
      MSLB1TZ9 =1
      MSLB1QZ9 =1
      MSLB1O3Z9=1
      MSLB1LZ9 =1
      MSLB1IZ9 =1
      MSLB1AZ9 =1
      MSLB1SVZ9=1
      MSLB1UZ0 =1
      MSLB1VZ0 =1
      MSLB1TZ0 =1
      MSLB1QZ0 =1
      MSLB1O3Z0=1
      MSLB1LZ0 =1
      MSLB1IZ0 =1
      MSLB1AZ0 =1
      MSLB1SVZ0=1
      MSLB1URL =1
      MSLB1VRL =1
      MSLB1WRL =1
      MSLB1DER =1

!*       Definite computation of pointers.

!     Attention: this order of fields in SLBUF1 is essential for
!                CUD-5 interpolation (because use of a global array
!                to compute zonal derivatives in LACUDL), i.e.
!                - first: high-order interpolated quantities (which
!                   require derivatives if LCUD=.T.).
!                - second: linearly interpolated quantities.
!                - then buffers containing derivatives.

      IF(LSLAG) THEN

        IF (LLP) WRITE (IU,*)
        IF (LLP) WRITE (IU,'(A)') ' 2) BUFFER SLBUF1:'

        ILVP2   = NFLEVG+2
        IPTX    = 1
        MSLBUF1 = IPTX

!        * Buffers for high order interpolations (cubic or CUD-5),
!          for terms other than vertical residual advections.
!          Derivatives are needed if CUD-5.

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
        IF(LGPO3) THEN
          MSLB1O39 = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1O39     = ',IPTX,ILVP2
          IPTX    = IPTX + ILVP2
        ENDIF
        IF(LADVAMV) THEN
          IF(LSPL.OR.LGPL) THEN
            MSLB1L9 = IPTX
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1L9     = ',IPTX,ILVP2
            IPTX    = IPTX + ILVP2
          ENDIF
          IF(LSPI.OR.LGPI) THEN
            MSLB1I9 = IPTX
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1I9     = ',IPTX,ILVP2
            IPTX    = IPTX + ILVP2
          ENDIF
          IF(LSPA.OR.LGPA) THEN
            MSLB1A9 = IPTX
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1A9     = ',IPTX,ILVP2
            IPTX    = IPTX + ILVP2
          ENDIF
        ENDIF
        MSLB1SP9 = IPTX
        IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1SP9    = ',IPTX,1
        IPTX     = IPTX + 1
        IF (NVLAG.EQ.2) THEN
          MSLB1C9  = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1C9     = ',IPTX,ILVP2
          IPTX     = IPTX + ILVP2
        ENDIF
        IF (NFPASS.NE.0) THEN
          MSLB1SV9 = IPTX
          IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1SV9    = ',IPTX
     &     ,ILVP2*NFPASS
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
        IF ((L2TLAW.OR.NODEC.EQ.2).AND.(NWLAG.EQ.1.OR.NWLAG.EQ.2)) THEN
          MSLB1U99 = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1U99    = ',IPTX,ILVP2
          IPTX     = IPTX + ILVP2
          MSLB1V99 = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1V99    = ',IPTX,ILVP2
          IPTX     = IPTX + ILVP2
        ENDIF
        IF ((L2TLAT.OR.NODEC.EQ.2).AND.(NTLAG.EQ.1.OR.NTLAG.EQ.2)) THEN
          MSLB1T99 = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1T99    = ',IPTX,ILVP2
          IPTX     = IPTX + ILVP2
        ENDIF
        IF ((NODEC.EQ.2).AND.(NVLAG.EQ.1.OR.NVLAG.EQ.2)) THEN
          MSLB1SP99 = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1SP99   = ',IPTX,1
          IPTX     = IPTX + 1
        ENDIF
        IF ((NODEC.EQ.2).AND.(NVLAG.EQ.2)) THEN
          MSLB1C99 = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1C99    = ',IPTX,ILVP2
          IPTX     = IPTX + ILVP2
        ENDIF

!        * Buffers for residual vertical advections.
!          Put first high-order interpolated quantities, then
!          linearly interpolated quantities.
!          Derivatives are needed if CUD-5 interpolations
!           (for NWLAG=2, NTLAG=2, NQLAG=2).

        IF (LVENIN) THEN
!          --- High order interpolations ---
          IF (NWLAG.EQ.2) THEN
            MSLB1UZ9 = IPTX
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1UZ9    = ',IPTX,ILVP2
            MSLB1UZ0 = IPTX +1
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1UZ0    = ',IPTX+1,NFLEVG
            IPTX     = IPTX + ILVP2
            MSLB1VZ9 = IPTX
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1VZ9    = ',IPTX,ILVP2
            MSLB1VZ0 = IPTX +1
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1VZ0    = ',IPTX+1,NFLEVG
            IPTX     = IPTX + ILVP2
          ENDIF
          IF (NTLAG.EQ.2) THEN
            MSLB1TZ9 = IPTX
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1TZ9    = ',IPTX,ILVP2
            MSLB1TZ0 = IPTX +1
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1TZ0    = ',IPTX+1,NFLEVG
            IPTX     = IPTX + ILVP2
          ENDIF
          IF (NQLAG.EQ.2) THEN
            MSLB1QZ9 = IPTX
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1QZ9    = ',IPTX,ILVP2
            MSLB1QZ0 = IPTX +1
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1QZ0    = ',IPTX+1,NFLEVG
            IPTX     = IPTX + ILVP2
          ENDIF
          IF(LGPO3) THEN
            MSLB1O3Z9= IPTX
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1O3Z9    = ',IPTX,ILVP2
            MSLB1O3Z0 = IPTX +1
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1O3Z0    = ',IPTX+1,NFLEVG
            IPTX    = IPTX + ILVP2
          ENDIF
          IF(LADVAMV) THEN
            IF(LSPL.OR.LGPL) THEN
              MSLB1LZ9= IPTX
              IF (LLP)
     &         WRITE(IU,'(1X,A14,2I4)') 'MSLB1LZ9    = ',IPTX,ILVP2
              MSLB1LZ0 = IPTX +1
              IF (LLP)
     &         WRITE(IU,'(1X,A14,2I4)') 'MSLB1LZ0    = ',IPTX+1,NFLEVG
              IPTX    = IPTX + ILVP2
            ENDIF
            IF(LSPI.OR.LGPI) THEN
              MSLB1IZ9= IPTX
              IF (LLP)
     &         WRITE(IU,'(1X,A14,2I4)') 'MSLB1IZ9    = ',IPTX,ILVP2
              MSLB1IZ0 = IPTX +1
              IF (LLP)
     &         WRITE(IU,'(1X,A14,2I4)') 'MSLB1IZ0    = ',IPTX+1,NFLEVG
              IPTX    = IPTX + ILVP2
            ENDIF
            IF(LSPA.OR.LGPA) THEN
              MSLB1AZ9= IPTX
              IF (LLP)
     &         WRITE(IU,'(1X,A14,2I4)') 'MSLB1AZ9    = ',IPTX,ILVP2
              MSLB1AZ0 = IPTX +1
              IF (LLP)
     &         WRITE(IU,'(1X,A14,2I4)') 'MSLB1AZ0    = ',IPTX+1,NFLEVG
              IPTX    = IPTX + ILVP2
            ENDIF
          ENDIF
          IF (NFPASS.NE.0) THEN
            MSLB1SVZ9= IPTX
            IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1SVZ9   = ',IPTX
     &       ,ILVP2*NFPASS
            MSLB1SVZ0= IPTX + 1
            IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1SVZ0   = ',IPTX+1 
     &       ,NFLEVG+ILVP2*(NFPASS-1)
            IPTX     = IPTX + ILVP2*NFPASS
          ENDIF
!          --- Linear interpolations ---
          IF (NWLAG.NE.2) THEN
            MSLB1UZ9 = IPTX
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1UZ9    = ',IPTX,ILVP2
            MSLB1UZ0 = IPTX +1
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1UZ0    = ',IPTX+1,NFLEVG
            IPTX     = IPTX + ILVP2
            MSLB1VZ9 = IPTX
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1VZ9    = ',IPTX,ILVP2
            MSLB1VZ0 = IPTX +1
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1VZ0    = ',IPTX+1,NFLEVG
            IPTX     = IPTX + ILVP2
          ENDIF
          IF (NTLAG.NE.2) THEN
            MSLB1TZ9 = IPTX
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1TZ9    = ',IPTX,ILVP2
            MSLB1TZ0 = IPTX +1
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1TZ0    = ',IPTX+1,NFLEVG
            IPTX     = IPTX + ILVP2
          ENDIF
          IF (NQLAG.NE.2) THEN
            MSLB1QZ9 = IPTX
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1QZ9    = ',IPTX,ILVP2
            MSLB1QZ0 = IPTX +1
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1QZ0    = ',IPTX+1,NFLEVG
            IPTX     = IPTX + ILVP2
          ENDIF
        ENDIF

!        * Buffers for linear interpolations (derivatives are useless),
!          for terms other than vertical residual advections.

        MSLB1UR0 = IPTX
        IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1UR0    = ',IPTX,ILVP2
        IPTX     = IPTX + ILVP2
        MSLB1VR0 = IPTX
        IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1VR0    = ',IPTX,ILVP2
        IPTX     = IPTX + ILVP2
        MSLB1WR0 = IPTX
        IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1WR0    = ',IPTX,ILVP2
        IPTX     = IPTX + ILVP2
        IF(NWLAG.NE.2) THEN
          MSLB1U0  = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1U0     = ',IPTX,ILVP2
          IPTX     = IPTX + ILVP2
          MSLB1V0  = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1V0     = ',IPTX,ILVP2
          IPTX     = IPTX + ILVP2
        ENDIF
        IF(NTLAG.NE.2) THEN
          MSLB1T0  = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1T0     = ',IPTX,ILVP2
          IPTX     = IPTX + ILVP2
        ENDIF
        IF(NQLAG.EQ.1.AND.LVENIN) THEN
          MSLB1Q0  = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1Q0     = ',IPTX,ILVP2
          IPTX     = IPTX + ILVP2
        ENDIF
        IF (NVLAG.EQ.1) THEN
          MSLB1SP0 = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1SP0    = ',IPTX,1
          IPTX     = IPTX + 1
          MSLB1C0  = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1C0     = ',IPTX,ILVP2
          IPTX     = IPTX + ILVP2
        ELSEIF (NVLAG.EQ.3) THEN
          MSLB1SP0 = IPTX
          IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1SP0    = ',IPTX,1
          IPTX     = IPTX + 1
          MSLB1C9  = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1C9     = ',IPTX,ILVP2
          IPTX     = IPTX + ILVP2
        ENDIF
        IF (LNHDYN) THEN
          IF(NSVDLAG.NE.2) THEN
            MSLB1VD0  = IPTX
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1VD0   = ',IPTX,ILVP2
            IPTX     = IPTX + ILVP2
          ENDIF
          IF(NSPDLAG.NE.2) THEN
            MSLB1PD0  = IPTX
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1PD0   = ',IPTX,ILVP2
            IPTX     = IPTX + ILVP2
          ENDIF
        ENDIF
        IF ((L2TLAW.OR.NODEC.EQ.2).AND.(NWLAG.EQ.3)) THEN
          MSLB1U99 = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1U99    = ',IPTX,ILVP2
          IPTX     = IPTX + ILVP2
          MSLB1V99 = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1V99    = ',IPTX,ILVP2
          IPTX     = IPTX + ILVP2
        ENDIF
        IF ((L2TLAT.OR.NODEC.EQ.2).AND.(NTLAG.EQ.3)) THEN
          MSLB1T99 = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1T99    = ',IPTX,ILVP2
          IPTX     = IPTX + ILVP2
        ENDIF
        IF ((NODEC.EQ.2).AND.(NVLAG.EQ.3)) THEN
          MSLB1C99 = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1C99    = ',IPTX,ILVP2
          IPTX     = IPTX + ILVP2
        ENDIF

!        * Global buffer for derivatives needed for CUD-5.
!          Caution! SLB1DER must absolutely be at the end of SLB1.

        IF (LCUD) THEN

          IPTXDER = 0
          IF (LL2TLFF1) THEN
            ISLB1DERUR9 = IPTXDER+IPTX
            IF (LLP) WRITE(IU,'(1X,A14,2I4)') 
     &       'MSLB1DERUR9 = ',ISLB1DERUR9,ILVP2
            IPTXDER  = IPTXDER + ILVP2
            ISLB1DERVR9 = IPTXDER+IPTX
            IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &       'MSLB1DERVR9 = ',ISLB1DERVR9,ILVP2
            IPTXDER  = IPTXDER + ILVP2
          ENDIF
          ISLB1DERU9  = IPTXDER+IPTX
          IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &     'MSLB1DERU9  = ',ISLB1DERU9,ILVP2
          IPTXDER  = IPTXDER + ILVP2
          ISLB1DERV9  = IPTXDER+IPTX
          IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &     'MSLB1DERV9  = ',ISLB1DERV9,ILVP2
          IPTXDER  = IPTXDER + ILVP2
          ISLB1DERT9  = IPTXDER+IPTX
          IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &     'MSLB1DERT9  = ',ISLB1DERT9,ILVP2
          IPTXDER  = IPTXDER + ILVP2
          ISLB1DERQ9  = IPTXDER+IPTX
          IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &     'MSLB1DERQ9  = ',ISLB1DERQ9,ILVP2
          IPTXDER  = IPTXDER + ILVP2
          IF(LADVAMV) THEN
            IF(LSPL.OR.LGPL) THEN
              ISLB1DERL9 = IPTXDER+IPTX
              IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &         'MSLB1DERL9  = ',ISLB1DERL9,ILVP2
              IPTXDER  = IPTXDER + ILVP2
            ENDIF
            IF(LSPI.OR.LGPI) THEN
              ISLB1DERI9 = IPTXDER+IPTX
              IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &         'MSLB1DERI9  = ',ISLB1DERI9,ILVP2
              IPTXDER  = IPTXDER + ILVP2
            ENDIF
            IF(LSPA.OR.LGPA) THEN
              ISLB1DERA9 = IPTXDER+IPTX
              IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &         'MSLB1DERA9  = ',ISLB1DERA9,ILVP2
              IPTXDER  = IPTXDER + ILVP2
            ENDIF
          ENDIF
          ISLB1DERSP9 = IPTXDER+IPTX
          IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &     'MSLB1DERSP9 = ',ISLB1DERSP9,1
          IPTXDER  = IPTXDER + 1
          IF (NVLAG.EQ.2) THEN
            ISLB1DERC9  = IPTXDER+IPTX
            IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &       'MSLB1DERC9  = ',ISLB1DERC9,ILVP2
            IPTXDER  = IPTXDER + ILVP2
          ENDIF
          IF (NFPASS.NE.0) THEN
            ISLB1DERSV9 = IPTXDER+IPTX
            IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &       'MSLB1DERSV9 = ',ISLB1DERSV9,ILVP2*NFPASS
            IPTXDER  = IPTXDER + ILVP2*NFPASS
          ENDIF
          IF ((L2TLAW.OR.NODEC.EQ.2)
     &     .AND.(NWLAG.EQ.1.OR.NWLAG.EQ.2)) THEN
            ISLB1DERU99 = IPTXDER+IPTX
            IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &       'MSLB1DERU99 = ',ISLB1DERU99,ILVP2
            IPTXDER  = IPTXDER + ILVP2
            ISLB1DERV99 = IPTXDER+IPTX
            IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &       'MSLB1DERV99 = ',ISLB1DERV99,ILVP2
            IPTXDER  = IPTXDER + ILVP2
          ENDIF
          IF ((L2TLAT.OR.NODEC.EQ.2)
     &     .AND.(NTLAG.EQ.1.OR.NTLAG.EQ.2)) THEN
            ISLB1DERT99 = IPTXDER+IPTX
            IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &       'MSLB1DERT99 = ',ISLB1DERT99,ILVP2
            IPTXDER  = IPTXDER + ILVP2
          ENDIF
          IF ((NODEC.EQ.2).AND.(NVLAG.EQ.1.OR.NVLAG.EQ.2)) THEN
            ISLB1DERSP99 = IPTXDER+IPTX
            IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &       'MSLB1DERSP99 = ',ISLB1DERSP99,1
            IPTXDER  = IPTXDER + 1
          ENDIF
          IF ((NODEC.EQ.2).AND.(NVLAG.EQ.2)) THEN
            ISLB1DERC99 = IPTXDER+IPTX
            IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &       'MSLB1DERC99 = ',ISLB1DERC99,ILVP2
            IPTXDER  = IPTXDER + ILVP2
          ENDIF

          IF (LVENIN) THEN
            IF (NWLAG.EQ.2) THEN
              ISLB1DERUZ9 = IPTXDER+IPTX
              IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &         'MSLB1DERUZ9 = ',ISLB1DERUZ9,ILVP2
              IPTXDER  = IPTXDER + ILVP2
              ISLB1DERVZ9 = IPTXDER+IPTX
              IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &         'MSLB1DERVZ9 = ',ISLB1DERVZ9,ILVP2
              IPTXDER  = IPTXDER + ILVP2
            ENDIF
            IF (NTLAG.EQ.2) THEN
              ISLB1DERTZ9 = IPTXDER+IPTX
              IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &         'MSLB1DERTZ9 = ',ISLB1DERTZ9,ILVP2
              IPTXDER  = IPTXDER + ILVP2
            ENDIF
            IF (NQLAG.EQ.2) THEN
              ISLB1DERQZ9 = IPTXDER+IPTX
              IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &         'MSLB1DERQZ9 = ',ISLB1DERQZ9,ILVP2
              IPTXDER  = IPTXDER + ILVP2
            ENDIF
            IF(LADVAMV) THEN
              IF(LSPL.OR.LGPL) THEN
                ISLB1DERLZ9 = IPTXDER+IPTX
                IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &           'MSLB1DERLZ9 = ',ISLB1DERLZ9,ILVP2
                IPTXDER  = IPTXDER + ILVP2
              ENDIF
              IF(LSPI.OR.LGPI) THEN
                ISLB1DERIZ9 = IPTXDER+IPTX
                IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &           'MSLB1DERIZ9 = ',ISLB1DERIZ9,ILVP2
                IPTXDER  = IPTXDER + ILVP2
              ENDIF
              IF(LSPA.OR.LGPA) THEN
                ISLB1DERAZ9 = IPTXDER+IPTX
                IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &           'MSLB1DERAZ9 = ',ISLB1DERAZ9,ILVP2
                IPTXDER  = IPTXDER + ILVP2
              ENDIF
            ENDIF
            IF (NFPASS.NE.0) THEN
              ISLB1DERSVZ9 = IPTXDER+IPTX
              IF (LLP) WRITE(IU,'(1X,A14,2I4)')
     &         'MSLB1DERSVZ9= ',ISLB1DERSVZ9,ILVP2*NFPASS
              IPTXDER  = IPTXDER + ILVP2*NFPASS
            ENDIF
          ENDIF

          NBFLDA = IPTXDER
          MSLB1DER = IPTX
          IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1DER    = ',IPTX,NBFLDA
          IPTX     = IPTX + NBFLDA

        ELSE

          IPTXDER = 0
          NBFLDA=0
          MSLB1DER = IPTX

        ENDIF

        MSLB1URL = MSLB1UR0 + 1
        IF (LLP)
     &   WRITE(IU,'(1X,A14,2I4)') 'MSLB1URL    = ',MSLB1URL,NFLEVG
        MSLB1VRL = MSLB1VR0 + 1
        IF (LLP)
     &   WRITE(IU,'(1X,A14,2I4)') 'MSLB1VRL    = ',MSLB1VRL,NFLEVG
        MSLB1WRL = MSLB1WR0 + 1
        IF (LLP)
     &   WRITE(IU,'(1X,A14,2I4)') 'MSLB1WRL    = ',MSLB1WRL,NFLEVG

        IFLDSLB1 = IPTX - 1

        IF(LD2D) THEN
          IF (NWLAG.EQ.1) THEN  
            NFLDSLB1=6
          ELSEIF (NWLAG.EQ.3) THEN
            NFLDSLB1=8
          ENDIF
          IF (LCUD) THEN
            NFLDSLB1=NFLDSLB1+3
            NBFLDA=3
          ELSE
            NBFLDA=0
          ENDIF
        ELSE
          NFLDSLB1 = IFLDSLB1
        ENDIF
      ELSE
        NFLDSLB1 = 0
        NBFLDA=0
      ENDIF

      IF (LLP) WRITE (IU,*)

!     ------------------------------------------------------------------

!*    2.   COMPUTE PARITIES FOR EXTENSION OVER POLE.
!          -----------------------------------------

      IF (LSLAG) THEN
        ALLOCATE(RPARSL1(NFLDSLB1))
        IF(LLP)WRITE(IU,9) 'RPARSL1  ',SIZE(RPARSL1),SHAPE(RPARSL1)
      ENDIF
 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      IF (LSLAG.AND.(.NOT.LD2D)) THEN

!        2.11 Computation of RPARSL1 for U,V,T,PD,VD,q,ql,qi,qa equations terms.

        DO JF=1,ILVP2
          IF (LL2TLFF1) THEN
            IUR9=MSLB1UR9-1
            RPARSL1(JF+IUR9)=-1.
            IVR9=MSLB1VR9-1
            RPARSL1(JF+IVR9)=-1.
          ENDIF
          IU9=MSLB1U9-1
          RPARSL1(JF+IU9)=-1.
          IV9=MSLB1V9-1
          RPARSL1(JF+IV9)=-1.
          IT9=MSLB1T9-1
          RPARSL1(JF+IT9)=1.
          IQ9=MSLB1Q9-1
          RPARSL1(JF+IQ9)=1.
          IF(LGPO3) THEN
            IO39=MSLB1O39-1
            RPARSL1(JF+IO39)=1.
          ENDIF
          IF(LADVAMV) THEN
            IF(LSPL.OR.LGPL) THEN
              IL9=MSLB1L9-1
              RPARSL1(JF+IL9)=1.
            ENDIF
            IF(LSPI.OR.LGPI) THEN
              II9=MSLB1I9-1
              RPARSL1(JF+II9)=1.
            ENDIF
            IF(LSPA.OR.LGPA) THEN
              IA9=MSLB1A9-1
              RPARSL1(JF+IA9)=1.
            ENDIF
          ENDIF
          IF (LNHDYN) THEN
            IVD9=MSLB1VD9-1
            RPARSL1(JF+IVD9)=1.
            IPD9=MSLB1PD9-1
            RPARSL1(JF+IPD9)=1.
            IY9=MSLB1Y9-1
            RPARSL1(JF+IY9)=1.
          ENDIF
          IUR0=MSLB1UR0-1
          RPARSL1(JF+IUR0)=-1.
          IVR0=MSLB1VR0-1
          RPARSL1(JF+IVR0)=-1.
          IWR0=MSLB1WR0-1
          RPARSL1(JF+IWR0)=1.
          IF (NWLAG.NE.2) THEN
            IU0=MSLB1U0-1
            RPARSL1(JF+IU0)=-1.
            IV0=MSLB1V0-1
            RPARSL1(JF+IV0)=-1.
          ENDIF
          IF (NTLAG.NE.2) THEN
            IT0=MSLB1T0-1
            RPARSL1(JF+IT0)=1.
          ENDIF
          IF (NQLAG.EQ.1.AND.LVENIN) THEN
            IQ0=MSLB1Q0-1
            RPARSL1(JF+IQ0)=1.
          ENDIF
          IF (LNHDYN) THEN
            IF (NSVDLAG.NE.2) THEN
              IVD0=MSLB1VD0-1
              RPARSL1(JF+IVD0)=1.
            ENDIF
            IF (NSPDLAG.NE.2) THEN
              IPD0=MSLB1PD0-1
              RPARSL1(JF+IPD0)=1.
            ENDIF
          ENDIF
          IF (L2TLAW.OR.NODEC.EQ.2) THEN
            IU99=MSLB1U99-1
            RPARSL1(JF+IU99)=-1.
            IV99=MSLB1V99-1
            RPARSL1(JF+IV99)=-1.
          ENDIF
          IF (L2TLAT.OR.NODEC.EQ.2) THEN
            IT99=MSLB1T99-1
            RPARSL1(JF+IT99)=1.
          ENDIF
          IF (LVENIN) THEN
            IUZ9=MSLB1UZ9-1
            RPARSL1(JF+IUZ9)=-1.
            IVZ9=MSLB1VZ9-1
            RPARSL1(JF+IVZ9)=-1.
            ITZ9=MSLB1TZ9-1
            RPARSL1(JF+ITZ9)=1.
            IQZ9=MSLB1QZ9-1
            RPARSL1(JF+IQZ9)=1.
            IF(LGPO3) THEN
              IO3Z9=MSLB1O3Z9-1
              RPARSL1(JF+IO3Z9)=1.
            ENDIF
            IF(LADVAMV) THEN
              IF(LSPL.OR.LGPL) THEN
                ILZ9=MSLB1LZ9-1
                RPARSL1(JF+ILZ9)=1.
              ENDIF
              IF(LSPI.OR.LGPI) THEN
                IIZ9=MSLB1IZ9-1
                RPARSL1(JF+IIZ9)=1.
              ENDIF
              IF(LSPA.OR.LGPA) THEN
                IAZ9=MSLB1AZ9-1
                RPARSL1(JF+IAZ9)=1.
              ENDIF
            ENDIF
          ENDIF
        ENDDO

!        2.12 Computation of RPARSL1 for passive scalars equations terms.

        DO JVAR=1,NFPASS
          DO JF=1,ILVP2
            ISV9=MSLB1SV9-1+(JVAR-1)*ILVP2
            RPARSL1(JF+ISV9)=1.
            IF (LVENIN) THEN
              ISVZ9=MSLB1SVZ9-1+(JVAR-1)*ILVP2
              RPARSL1(JF+ISVZ9)=1.
            ENDIF
          ENDDO
        ENDDO

!        2.13 Computation of RPARSL1 for 3D continuity equation terms.

        DO JF=1,ILVP2
          IF (NVLAG.EQ.1) THEN
            IC0=MSLB1C0-1
            RPARSL1(JF+IC0)=1.
          ELSEIF (NVLAG.EQ.2.OR.NVLAG.EQ.3) THEN
            IC9=MSLB1C9-1
            RPARSL1(JF+IC9)=1.
          ENDIF
          IF ((NODEC.EQ.2).AND.(NVLAG.EQ.2.OR.NVLAG.EQ.3)) THEN
            IC99=MSLB1C99-1
            RPARSL1(JF+IC99)=1.
          ENDIF
        ENDDO

!        2.14 Computation of RPARSL1 for 2D continuity equation terms.

        IF (NVLAG.EQ.1.OR.NVLAG.EQ.3) THEN
          ISP0=MSLB1SP0-1
          RPARSL1(1+ISP0)=1.
          ISP9=MSLB1SP9-1
          RPARSL1(1+ISP9)=1.
        ELSEIF (NVLAG.EQ.2) THEN
          ISP9=MSLB1SP9-1
          RPARSL1(1+ISP9)=1.
        ENDIF
        IF ((NODEC.EQ.2).AND.(NVLAG.EQ.1.OR.NVLAG.EQ.2)) THEN
          ISP99=MSLB1SP99-1
          RPARSL1(1+ISP99)=1.
        ENDIF

!        2.2 Computation of RPARSL1 for derivatives needed 
!            for CUD-5 interpolations.

        IF (LCUD) THEN

!           * 2.21 Derivative of U,V,T,q,ql,qi,qa equations terms:

          DO JF=1,ILVP2
            IF (LL2TLFF1) THEN
              IDERUR9=ISLB1DERUR9-1
              RPARSL1(JF+IDERUR9)=-1.
              IDERVR9=ISLB1DERVR9-1
              RPARSL1(JF+IDERVR9)=-1.
            ENDIF
            IDERU9=ISLB1DERU9-1
            RPARSL1(JF+IDERU9)=-1.
            IDERV9=ISLB1DERV9-1
            RPARSL1(JF+IDERV9)=-1.
            IDERT9=ISLB1DERT9-1
            RPARSL1(JF+IDERT9)= 1.
            IDERQ9=ISLB1DERQ9-1
            RPARSL1(JF+IDERQ9)= 1.
            IF(LADVAMV) THEN
              IF(LSPL.OR.LGPL) THEN
                IDERL9=ISLB1DERL9-1
                RPARSL1(JF+IDERL9)=1.
              ENDIF
              IF(LSPI.OR.LGPI) THEN
                IDERI9=ISLB1DERI9-1
                RPARSL1(JF+IDERI9)=1.
              ENDIF
              IF(LSPA.OR.LGPA) THEN
                IDERA9=ISLB1DERA9-1
                RPARSL1(JF+IDERA9)=1.
              ENDIF
            ENDIF
            IF ((L2TLAW.OR.NODEC.EQ.2)
     &       .AND.(NWLAG.EQ.1.OR.NWLAG.EQ.2)) THEN
              IDERU99=ISLB1DERU99-1
              RPARSL1(JF+IDERU99)=-1.
              IDERV99=ISLB1DERV99-1
              RPARSL1(JF+IDERV99)=-1.
            ENDIF
            IF ((L2TLAT.OR.NODEC.EQ.2)
     &       .AND.(NTLAG.EQ.1.OR.NTLAG.EQ.2)) THEN
              IDERT99=ISLB1DERT99-1
              RPARSL1(JF+IDERT99)=1.
            ENDIF
            IF (LVENIN) THEN
              IF (NWLAG.EQ.2) THEN
                IDERUZ9=ISLB1DERUZ9-1
                RPARSL1(JF+IDERUZ9)=-1.
                IDERVZ9=ISLB1DERVZ9-1
                RPARSL1(JF+IDERVZ9)=-1.
              ENDIF
              IF (NTLAG.EQ.2) THEN
                IDERTZ9=ISLB1DERTZ9-1
                RPARSL1(JF+IDERTZ9)=1.
              ENDIF
              IF (NQLAG.EQ.2) THEN
                IDERQZ9=ISLB1DERQZ9-1
                RPARSL1(JF+IDERQZ9)=1.
              ENDIF
              IF(LADVAMV) THEN
                IF(LSPL.OR.LGPL) THEN
                  IDERLZ9=ISLB1DERLZ9-1
                  RPARSL1(JF+IDERLZ9)=1.
                ENDIF
                IF(LSPI.OR.LGPI) THEN
                  IDERIZ9=ISLB1DERIZ9-1
                  RPARSL1(JF+IDERIZ9)=1.
                ENDIF
                IF(LSPA.OR.LGPA) THEN
                  IDERAZ9=ISLB1DERAZ9-1
                  RPARSL1(JF+IDERAZ9)=1.
                ENDIF
              ENDIF
            ENDIF
          ENDDO

!           * 2.22 Derivative of passive scalars equations terms:

          DO JVAR=1,NFPASS
            DO JF=1,ILVP2
              IDERSV9=ISLB1DERSV9-1+(JVAR-1)*ILVP2
              RPARSL1(JF+IDERSV9)=1.
              IF (LVENIN) THEN
                IDERSVZ9=ISLB1DERSVZ9-1+(JVAR-1)*ILVP2
                RPARSL1(JF+IDERSVZ9)=1.
              ENDIF
            ENDDO
          ENDDO

!           * 2.23 Derivative of 3D continuity equation terms.

          DO JF=1,ILVP2
            IF (NVLAG.EQ.2) THEN
              IDERC9=ISLB1DERC9-1
              RPARSL1(JF+IDERC9)=1.
            ENDIF
            IF ((NODEC.EQ.2).AND.(NVLAG.EQ.2)) THEN
              IDERC99=ISLB1DERC99-1
              RPARSL1(JF+IDERC99)=1.
            ENDIF
          ENDDO

!           * 2.24 Derivative of 2D continuity equation terms.
          IDERSP9=ISLB1DERSP9-1
          RPARSL1(1+IDERSP9)=1.
          IF ((NODEC.EQ.2).AND.(NVLAG.EQ.1.OR.NVLAG.EQ.2)) THEN
            IDERSP99=ISLB1DERSP99-1
            RPARSL1(1+IDERSP99)=1.
          ENDIF

        ENDIF

      ENDIF

      IF (LSLAG.AND.LD2D) THEN
        RPARSL1(1)=-1.0
        RPARSL1(2)=-1.0
        RPARSL1(3)=+1.0
        IZP=3
        IF (NWLAG.EQ.3) THEN
          RPARSL1(4)=-1.0
          RPARSL1(5)=-1.0
          IZP=5
        ENDIF
        RPARSL1(IZP+1)=+1.0
        RPARSL1(IZP+2)=-1.0
        RPARSL1(IZP+3)=-1.0
        IF (LCUD) THEN
          RPARSL1(IZP+4)=-1.0
          RPARSL1(IZP+5)=-1.0
          RPARSL1(IZP+6)=+1.0
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUSLB
