      SUBROUTINE SUSLB2


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NPRINTLEV,LSLAG    ,LALLOPR  ,NCONF
      USE YOMDYN   , ONLY : NVLAG    ,NWLAG
      USE YOMSC2   , ONLY : NFLDSLB1 ,NFLDSLB2 ,NBFLDA
      USE PTRSLB1  , ONLY : RPARSL1  ,MSLBUF1  ,MSLB1U9  ,MSLB1V9  ,
     &            MSLB1T9  ,MSLB1Q9  ,MSLB1O39 ,MSLB1L9  ,MSLB1I9  ,
     &            MSLB1A9  ,MSLB1SV9 ,MSLB1PD9 ,MSLB1VD9 ,MSLB1Y9  ,
     &            MSLB1UR0 ,MSLB1VR0 ,MSLB1WR0 ,MSLB1UR9 ,MSLB1VR9 ,
     &            MSLB1U0  ,MSLB1V0  ,
     &            MSLB1T0  ,MSLB1Q0  ,MSLB1PD0 ,MSLB1VD0 ,MSLB1C9  ,
     &            MSLB1SP9 ,MSLB1SP0 ,MSLB1C0  ,
     &            MSLB1UZ9 ,MSLB1VZ9 ,
     &            MSLB1TZ9 ,MSLB1QZ9 ,MSLB1O3Z9,MSLB1LZ9 ,MSLB1IZ9 ,
     &            MSLB1AZ9 ,MSLB1SVZ9,MSLB1UZ0 ,MSLB1VZ0 ,MSLB1TZ0 ,
     &            MSLB1QZ0 ,MSLB1O3Z0,MSLB1LZ0 ,MSLB1IZ0 ,MSLB1AZ0 ,
     &            MSLB1SVZ0,MSLB1URL ,MSLB1VRL ,MSLB1WRL ,MSLB1DER ,
     &            MSLB1UR05,MSLB1VR05,MSLB1U05 ,MSLB1V05 ,MSLB1SP05,
     &            MSLB1U95 ,MSLB1V95 ,MSLB1SP95
      USE PTRSLB2  , ONLY : MSLBUF2  ,MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,
     &            MSLB2Q1  ,MSLB2O31 ,MSLB2L1  ,MSLB2I1  ,MSLB2A1  ,
     &            MSLB2PD1 ,MSLB2VD1 ,MSLB2Y1  ,MSLB2SV1 ,MSLB2SP1 ,
     &            MSLB2U0  ,MSLB2V0  ,MSLB2T0  ,MSLB2SP0 ,MSLB2U9  ,
     &            MSLB2V9  ,MSLB2T9  ,MSLB2Q9  ,MSLB2O39 ,MSLB2L9  ,
     &            MSLB2I9  ,MSLB2A9  ,MSLB2PD9 ,MSLB2VD9 ,MSLB2SV9 ,
     &            MSLB2SP9 ,MSLB2USI ,MSLB2VSI ,MSLB2TSI ,MSLB2PDSI,
     &            MSLB2VDSI,MSLB2SPSI,MSLB2VVEL,MSLB2URL ,MSLB2VRL ,
     &            MSLB2WRL ,MSLB2E1  ,MSLB2E9  ,MSLB2URL5,MSLB2VRL5

#ifdef DOC

!**** *SUSLB2  - Setup relative pointers of PTRSLB1 and PTRSLB2 for 2D model.

!     Purpose.
!     --------
!           Initialize PTRSLB1 and PTRSLB2, modules that contain
!           the relative pointers for the semi-lagrangian buffers.
!           These are used in CPG2 and CPG2LAG to compute the absolute
!           pointers required. Also computes the parities needed for
!           the extension of semi-lagrangian buffer 1 over the poles.
!           Compute total number of fields in semi-lagrangian buffers.

!**   Interface.
!     ----------
!        *CALL* *SUSLB2*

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
!        K. YESSAD (after SUSLB): move all 2D calculations of SUSLB in SUSLB2.

!     Modifications.
!     --------------
!        Original : 98-08-04
!        Modified 98-12-15 by C.Temperton (new pointers for TL/AD)
!     ------------------------------------------------------------------

#endif
      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------

!*    1.   COMPUTE RELATIVE POINTERS FOR SEMI LAGRANGIAN BUFFERS.
!          -----------------------------------------------------

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR
      IU = NULOUT
      IF (LLP) WRITE (IU,*)
      IF (LLP) WRITE (IU,'(A,/)') ' SUSLB2 PRINTOUT : POINTERS,NFIELDS'

!*       1.1  COMPUTE POINTERS FOR SLBUF2

!*       Preliminary set pointers to 1 to prevent use of unitialised variables.
!*       (All the pointers, including those used only in the 3D model).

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
      MSLB2E1  =1
      MSLB2E9  =1
      MSLB2URL5=1
      MSLB2VRL5=1

!*       Definite computation of useful pointers.

      IF (LLP) WRITE (IU,'(A)') ' 1) BUFFER SLBUF2:'
      IPTX    = 1
      MSLBUF2 = IPTX

      MSLB2U1 = IPTX
      IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2U1   = ',IPTX,1
      IPTX    = IPTX + 1
      MSLB2V1 = IPTX
      IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2V1   = ',IPTX,1
      IPTX    = IPTX + 1
      MSLB2SP1= IPTX
      IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2SP1  = ',IPTX,1
      IPTX    = IPTX + 1

      IF (LSLAG) THEN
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
        IF (NCONF.EQ.421.OR.NCONF.EQ.521) THEN
          MSLB2URL5 = IPTX
          IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2URL5 = ',IPTX,1
          IPTX      = IPTX + 1
          MSLB2VRL5 = IPTX
          IF (LLP) WRITE(IU,'(1X,A12,2I4)') 'MSLB2VRL5 = ',IPTX,1
          IPTX      = IPTX + 1
        ENDIF
      ENDIF

      IFLDSLB2 = IPTX-1
      NFLDSLB2 = IFLDSLB2

!*       1.2  COMPUTE POINTERS FOR SLBUF1

!*       Preliminary set pointers to 1 to prevent use of unitialised variables.
!*       (All the pointers, including those used only in the 3D model).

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
      MSLB1UR05=1
      MSLB1VR05=1
      MSLB1U05 =1
      MSLB1V05 =1
      MSLB1SP05=1
      MSLB1U95 =1
      MSLB1V95 =1
      MSLB1SP95=1
      MSLB1DER =1

!*       Definite computation of useful pointers.

!        Order is:
!         - first: high-order interpolated quantities.
!         - second: linearly interpolated quantities.
!         - then repeat for trajectory variables in case of TL/AD

      IF(LSLAG) THEN

        IF (LLP) WRITE (IU,*)
        IF (LLP) WRITE (IU,'(A)') ' 2) BUFFER SLBUF1:'

        IPTX    = 1
        MSLBUF1 = IPTX

!        * Buffers for high order interpolations.

        MSLB1U9  = IPTX
        IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1U9     = ',IPTX,1
        IPTX     = IPTX + 1
        MSLB1V9  = IPTX
        IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1V9     = ',IPTX,1
        IPTX     = IPTX + 1
        MSLB1SP9 = IPTX
        IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1SP9    = ',IPTX,1
        IPTX     = IPTX + 1

!        * Buffers for linear interpolations.

        MSLB1UR0 = IPTX
        IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1UR0    = ',IPTX,1
        IPTX     = IPTX + 1
        MSLB1VR0 = IPTX
        IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1VR0    = ',IPTX,1
        IPTX     = IPTX + 1
        IF(NWLAG.EQ.3) THEN
          MSLB1U0  = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1U0     = ',IPTX,1
          IPTX     = IPTX + 1
          MSLB1V0  = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1V0     = ',IPTX,1
          IPTX     = IPTX + 1
        ENDIF
        IF ((NVLAG.EQ.1).OR.(NVLAG.EQ.3)) THEN
          MSLB1SP0 = IPTX
          IF (LLP)
     &     WRITE(IU,'(1X,A14,2I4)') 'MSLB1SP0    = ',IPTX,1
          IPTX     = IPTX + 1
        ENDIF
    
        IF (NCONF.EQ.421.OR.NCONF.EQ.521) THEN

!          * Buffers for high order interpolations.

          MSLB1U95 = IPTX
          IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1U95    = ',IPTX,1
          IPTX     = IPTX + 1
          MSLB1V95 = IPTX
          IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1V95    = ',IPTX,1
          IPTX     = IPTX + 1
          MSLB1SP95= IPTX
          IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1SP95   = ',IPTX,1
          IPTX     = IPTX + 1

!          * Buffers for linear interpolations.

          MSLB1UR05= IPTX
          IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1UR05   = ',IPTX,1
          IPTX     = IPTX + 1
          MSLB1VR05= IPTX
          IF (LLP) WRITE(IU,'(1X,A14,2I4)') 'MSLB1VR05   = ',IPTX,1
          IPTX     = IPTX + 1
          IF(NWLAG.EQ.3) THEN
            MSLB1U05 = IPTX
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1U05    = ',IPTX,1
            IPTX     = IPTX + 1
            MSLB1V05 = IPTX
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1V05    = ',IPTX,1
            IPTX     = IPTX + 1
          ENDIF
          IF ((NVLAG.EQ.1).OR.(NVLAG.EQ.3)) THEN
            MSLB1SP05= IPTX
            IF (LLP)
     &       WRITE(IU,'(1X,A14,2I4)') 'MSLB1SP05   = ',IPTX,1
            IPTX     = IPTX + 1
          ENDIF

        ENDIF

!        * Variables linked to CUD-5 interpolations 
!          (no CUD-5 interpolations for 2D model).

        IPTXDER = 0
        NBFLDA=0
        MSLB1DER = IPTX

!        * Additional pointers equivalencing some other pointers.
!        * (Are these still useful ? -- C.T. )

        MSLB1URL = MSLB1UR0
        IF (LLP)
     &   WRITE(IU,'(1X,A14,2I4)') 'MSLB1URL    = ',MSLB1URL,1
        MSLB1VRL = MSLB1VR0
        IF (LLP)
     &   WRITE(IU,'(1X,A14,2I4)') 'MSLB1VRL    = ',MSLB1VRL,1

        IFLDSLB1 = IPTX - 1
        NFLDSLB1 = IFLDSLB1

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

      IF (LSLAG) THEN
        RPARSL1(MSLB1U9)=-1.0
        RPARSL1(MSLB1V9)=-1.0
        RPARSL1(MSLB1SP9)=+1.0
        RPARSL1(MSLB1UR0)=-1.0
        RPARSL1(MSLB1VR0)=-1.0
        IF(NWLAG.EQ.3) THEN
          RPARSL1(MSLB1U0)=-1.0
          RPARSL1(MSLB1V0)=-1.0
        ENDIF
        IF ((NVLAG.EQ.1).OR.(NVLAG.EQ.3)) THEN
          RPARSL1(MSLB1SP0)=+1.0
        ENDIF
        IF (NCONF.EQ.421.OR.NCONF.EQ.521) THEN
          RPARSL1(MSLB1U95)=-1.0
          RPARSL1(MSLB1V95)=-1.0
          RPARSL1(MSLB1SP95)=+1.0
          RPARSL1(MSLB1UR05)=-1.0
          RPARSL1(MSLB1VR05)=-1.0
          IF(NWLAG.EQ.3) THEN
            RPARSL1(MSLB1U05)=-1.0
            RPARSL1(MSLB1V05)=-1.0
          ENDIF
          IF ((NVLAG.EQ.1).OR.(NVLAG.EQ.3)) THEN
            RPARSL1(MSLB1SP05)=+1.0
          ENDIF
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUSLB2
