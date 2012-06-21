      SUBROUTINE SUFPTRINV(KFLEN,KVAR,KFIELD)

! ------------------------------------------------------------------

!**** *SUFPTRINV * - initialise data structures for transposition
!                    of grid point data from latitudinal structure to
!                    column,for FULL-POS post-processed fields
!                    which are spectrally fitted.
!                    Is used only in distributed memory.

!     Purpose.
!     --------
!        To initialise KFIELD and KVAR data structures used to drive
!        calls to TRLTOG for specific work configurations.


!**   Interface.
!     ----------
!        *CALL* *SUFPTRINV

!        Explicit arguments :
!        --------------------
!        INPUT:
!          KFLEN    : number of post-processed variables.

!        OUTPUT:
!          KVAR     : number of variables to transpose.
!          KFIELD   : contains DM-global numbering of fields to transpose.

!        Implicit arguments :
!        --------------------
!        See #include below.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     None
!     Is called by FTDIRH

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentations about FULL-POS and spectral transforms.

!     Author.
!     -------
!        K. YESSAD (97-06-24) after routine SUTRINV of Lars ISAKSEN.

!     Modifications.
!     --------------

! ------------------------------------------------------------------


      USE YOMCT0   , ONLY : NPRGPEW
      USE YOMFP4   , ONLY : NGT0FPB

      IMPLICIT LOGICAL (L)

!     DUMMY:
      INTEGER,INTENT(OUT) :: KFIELD(2,KFLEN,NPRGPEW)
      INTEGER,INTENT(OUT) :: KVAR(NPRGPEW)

      IF (NPRGPEW.GT.1) THEN
        CALL ABOR1(' SUFPTRINV: NOT YET CODED FOR NPRGPEW > 1')
      ENDIF

      DO JROCB=1,NPRGPEW

        DO JJ=1,KFLEN
          KFIELD(1,JJ,JROCB)=999
          KFIELD(2,JJ,JROCB)=-999
        ENDDO


!C      numfpll and nptrfpll are not yet coded, to be coded later.
!C      IFLEVL=NUMFPLL(JROCB)
!C      IPTR=NPTRFPLL(JROCB)
!C      IFLEVG=DM-global number of PP levels.
!C
!C      provisional code valid only for nprgpew=1
!C      (for nprgpew>1 it will be necessary to proceed variable by
!C      variable, use quantities or code of SUVFPOS+CPVPOSPR) :
        IFLEVL=NGT0FPB
        IFLEVG=NGT0FPB
        IPTR=1

        IVAR=1
        IF( IFLEVL.GE.1 ) THEN
          KFIELD(1,IVAR,JROCB)=IPTR
          KFIELD(2,IVAR,JROCB)=IPTR+IFLEVL-1
          IVAR=IVAR+1
        ENDIF
        IPTR=IPTR+IFLEVG

!       Update number of variables to be transposed by TRLTOG 

        KVAR(JROCB)=IVAR-1

        IF ( IVAR-1.GT.KFLEN ) THEN
          CALL ABOR1(' SUFPTRINV : INSUFFICIENT SPACE IN KFIELD')
        ENDIF

      ENDDO

! ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUFPTRINV
