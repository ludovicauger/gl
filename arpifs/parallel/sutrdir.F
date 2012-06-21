      SUBROUTINE SUTRDIR(CDCONF,KVAR,KFIELD,KFLEN)

!**** *sutrdir * - initialise data structures for transposition
!                   of grid point data from column structure to
!                   latitudinal

!     Purpose.
!     --------
!        To initialise KFIELD and KVAR data structures used to drive
!        calls to TRGTOL for specific work configurations.


!**   Interface.
!     ----------
!        *call* *sutrdir

!        Explicit arguments :
!        --------------------
!          CDCONF  -  Configuration
!          KVAR    -  Number of fields types to be transposed for each
!                     B-set
!          KFIELD  -  Range of fields for each field type and B-set
!          KFLEN   -  Dimensioning for number of field types

!        Implicit arguments :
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
!        Lars Isaksen 94-02-14

!     Modifications.
!     --------------

!        G.Mozdzynski 95-06-19  Make more flexible to permit other
!                               work configurations.

      USE YOMDIM   , ONLY : NFLEVG   ,NFTHER   ,NFPASS   ,NFAUX
      USE YOMCT0   , ONLY : NPRTRV
      USE YOMPPW   , ONLY : NFPP3E   ,NFMP3E
      USE YOMMP    , ONLY : NUMLL    ,NPTRLL   ,NPSURF

      IMPLICIT LOGICAL (L)

      CHARACTER*1 CDCONF
      INTEGER KFIELD(2,KFLEN,NPRTRV)
      INTEGER KVAR(NPRTRV)

      DO JROCB=1,NPRTRV

! Initialize the tables to simplify transposition routines

        DO J=1,KFLEN
          KFIELD(1,J,JROCB)=999
          KFIELD(2,J,JROCB)=-999
        ENDDO

        IFLEV =NUMLL(JROCB)
        IPTR=NPTRLL(JROCB)
        IVAR=1

        IF (CDCONF.NE.'0') THEN


!      U
          IF( IFLEV.GE.1 )THEN
            KFIELD(1,IVAR,JROCB)=IPTR
            KFIELD(2,IVAR,JROCB)=IPTR+IFLEV-1
            IVAR=IVAR+1
          ENDIF
          IPTR=IPTR+NFLEVG

!      V
          IF( IFLEV.GE.1 )THEN
            KFIELD(1,IVAR,JROCB)=IPTR
            KFIELD(2,IVAR,JROCB)=IPTR+IFLEV-1
            IVAR=IVAR+1
          ENDIF
          IPTR=IPTR+NFLEVG

!      SURFACE PRESSURE
          IF(NPSURF(JROCB).EQ.1) THEN
            IPTR=IPTR-NPTRLL(JROCB)+1
            KFIELD(1,IVAR,JROCB)=IPTR
            KFIELD(2,IVAR,JROCB)=IPTR
            IVAR=IVAR+1
            IPTR=IPTR+NPTRLL(JROCB)-1
          ENDIF
          IPTR=IPTR+1

!      THERMODYNAMIC VARIABLES
          DO JV=1,NFTHER
            IF( IFLEV.GE.1 )THEN
              KFIELD(1,IVAR,JROCB)=IPTR
              KFIELD(2,IVAR,JROCB)=IPTR+IFLEV-1
              IVAR=IVAR+1
            ENDIF
            IPTR=IPTR+NFLEVG
          ENDDO

!      PASSIVE SCALARS.
          DO JV=1,NFPASS
            IF( IFLEV.GE.1 )THEN
              KFIELD(1,IVAR,JROCB)=IPTR
              KFIELD(2,IVAR,JROCB)=IPTR+IFLEV-1
              IVAR=IVAR+1
            ENDIF
            IPTR=IPTR+NFLEVG
          ENDDO


!      AUXILLARY VARIABLES.
          LLA=CDCONF.EQ.'A' .OR. CDCONF.EQ.'T'
          LLB=CDCONF.EQ.'B'
          LLC=CDCONF.EQ.'C'

          IF(LLA)THEN
            IVARS=NFAUX
          ELSEIF(LLB)THEN
            IVARS=NFPP3E
          ELSEIF(LLC)THEN
            IVARS=NFMP3E
          ELSE
            IVARS=0
            CALL ABOR1(' SUTRDIR : UNKNOWN CONFIGURATION ')
          ENDIF
          DO JV=1,IVARS
            IF( IFLEV.GE.1 )THEN
              KFIELD(1,IVAR,JROCB)=IPTR
              KFIELD(2,IVAR,JROCB)=IPTR+IFLEV-1
              IVAR=IVAR+1
            ENDIF
            IPTR=IPTR+NFLEVG
          ENDDO

        ENDIF


! Update number of variables to be transposed by trgtol

        KVAR(JROCB)=IVAR-1

        IF( IVAR-1.GT.KFLEN )THEN
          CALL ABOR1(' SUTRDIR : INSUFFICIENT SPACE IN KFIELD')
        ENDIF

      ENDDO

      RETURN
      END SUBROUTINE SUTRDIR
