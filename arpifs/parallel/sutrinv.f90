      SUBROUTINE SUTRINV(CDCONF,KVAR,KFIELD,KFLEN,LDDERR,LDOROG)

!**** *sutrinv * - initialise data structures for transposition
!                   of grid point data from latitudinal structure to
!                   column

!     Purpose.
!     --------
!        To initialise KFIELD and KVAR data structures used to drive
!        calls to TRLTOG for specific work configurations.


!**   Interface.
!     ----------
!        *call* *sutrinv

!        Explicit arguments :
!        --------------------
!          CDCONF  -  Configuration
!          KVAR    -  Number of field types to be transposed for each B-set
!          KFIELD  -  Range of fields for each field type and B-set
!          KFLEN   -  Dimensioning for number of field types
!          LDDERR  -  T if derivatives are transposed
!          LDOROG  -  T if orography is transposed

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

!        G.Mozdzynski 95-06-20  Make more flexible to permit other
!                               work configurations.

      USE YOMCT0   , ONLY : NPRTRV   ,LRUBC
      USE YOMDIM   , ONLY : NFLEVG   ,NFTHER   ,NFPASS   ,LVOR     ,
     &            LGRAQ    ,LADER    ,LUVDER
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

        IFLEV = NUMLL(JROCB)
        IPTR=NPTRLL(JROCB)
        IVAR=1

        IF (CDCONF.NE.'0') THEN


!*       1.1      VORTICITY
          IF(LVOR.AND.LADER.AND.LDDERR) THEN
            IF( IFLEV.GE.1 )THEN
              KFIELD(1,IVAR,JROCB)=IPTR
              KFIELD(2,IVAR,JROCB)=IPTR+IFLEV-1
              IVAR=IVAR+1
            ENDIF
            IPTR=IPTR+NFLEVG
          ENDIF

!*       1.2      DIVERGENCE
          IF(LADER.AND.LDDERR) THEN
            IF( IFLEV.GE.1 )THEN
              KFIELD(1,IVAR,JROCB)=IPTR
              KFIELD(2,IVAR,JROCB)=IPTR+IFLEV-1
              IVAR=IVAR+1
            ENDIF
            IPTR=IPTR+NFLEVG
          ENDIF

!*       1.3      U
          IF( IFLEV.GE.1 )THEN
            KFIELD(1,IVAR,JROCB)=IPTR
            KFIELD(2,IVAR,JROCB)=IPTR+IFLEV-1
            IVAR=IVAR+1
          ENDIF
          IPTR=IPTR+NFLEVG

!*       1.4      V
          IF( IFLEV.GE.1 )THEN
            KFIELD(1,IVAR,JROCB)=IPTR
            KFIELD(2,IVAR,JROCB)=IPTR+IFLEV-1
            IVAR=IVAR+1
          ENDIF
          IPTR=IPTR+NFLEVG

!*       1.5      SURFACE PRESSURE
          IF(NPSURF(JROCB).EQ.1) THEN
            IPTR=IPTR-NPTRLL(JROCB)+1
            KFIELD(1,IVAR,JROCB)=IPTR
            KFIELD(2,IVAR,JROCB)=IPTR
            IVAR=IVAR+1
            IPTR=IPTR+NPTRLL(JROCB)-1
          ENDIF
          IPTR=IPTR+1
!*       1.5.1   ETA DOT TOP
          IF(LRUBC)THEN
            KFIELD(1,IVAR,JROCB)=IPTR
            KFIELD(2,IVAR,JROCB)=IPTR
            IVAR=IVAR+1
            IPTR=IPTR+1
          ENDIF         

!*       1.6      PASSIVE SCALARS.
          DO JV=1,NFPASS
            IF( IFLEV.GE.1 )THEN
              KFIELD(1,IVAR,JROCB)=IPTR
              KFIELD(2,IVAR,JROCB)=IPTR+IFLEV-1
              IVAR=IVAR+1
            ENDIF
            IPTR=IPTR+NFLEVG
          ENDDO

!*       1.7      THERMODYNAMIC VARIABLES
          DO JV=1,NFTHER
            IF( IFLEV.GE.1 )THEN
              KFIELD(1,IVAR,JROCB)=IPTR
              KFIELD(2,IVAR,JROCB)=IPTR+IFLEV-1
              IVAR=IVAR+1
            ENDIF
            IPTR=IPTR+NFLEVG
          ENDDO

!*       1.8   OROGRAPHY
          IF(LDOROG)THEN
            KFIELD(1,IVAR,JROCB)=IPTR
            KFIELD(2,IVAR,JROCB)=IPTR
            IVAR=IVAR+1
            IPTR=IPTR+1
          ENDIF

!     ------------------------------------------------------------------

!*       3.    NORTH-SOUTH DERIVATIVES.
!              ------------------------

          IF(LADER.AND.LDDERR) THEN

!*       3.1      SURFACE PRESSURE
            IF(NPSURF(JROCB).EQ.1) THEN
              IPTR=IPTR-NPTRLL(JROCB)+1
              KFIELD(1,IVAR,JROCB)=IPTR
              KFIELD(2,IVAR,JROCB)=IPTR
              IVAR=IVAR+1
              IPTR=IPTR+NPTRLL(JROCB)-1
            ENDIF
            IPTR=IPTR+1

!*       3.2      PASSIV SCALARS
            DO JV=1,NFPASS
              IF( IFLEV.GE.1 )THEN
                KFIELD(1,IVAR,JROCB)=IPTR
                KFIELD(2,IVAR,JROCB)=IPTR+IFLEV-1
                IVAR=IVAR+1
              ENDIF
              IPTR=IPTR+NFLEVG
            ENDDO

!*       3.3      THERMODYNAMIC VARIABLES
            IF(LGRAQ) THEN
              IFTHER=NFTHER
            ELSE
              IFTHER=MIN(1,NFTHER)
            ENDIF
            DO JV=1,IFTHER
              IF( IFLEV.GE.1 )THEN
                KFIELD(1,IVAR,JROCB)=IPTR
                KFIELD(2,IVAR,JROCB)=IPTR+IFLEV-1
                IVAR=IVAR+1
              ENDIF
              IPTR=IPTR+NFLEVG
            ENDDO

          ENDIF

!*       3.4   OROGRAPHY
          IF(LDOROG)THEN
            KFIELD(1,IVAR,JROCB)=IPTR
            KFIELD(2,IVAR,JROCB)=IPTR
            IVAR=IVAR+1
            IPTR=IPTR+1
          ENDIF

!     ------------------------------------------------------------------

!*       2.    EAST-WEST DERIVATIVES.
!              ----------------------

          IF(LUVDER.AND.LDDERR) THEN

!*       2.1      U
            IF( IFLEV.GE.1 )THEN
              KFIELD(1,IVAR,JROCB)=IPTR
              KFIELD(2,IVAR,JROCB)=IPTR+IFLEV-1
              IVAR=IVAR+1
            ENDIF
            IPTR=IPTR+NFLEVG

!*       2.2      V
            IF( IFLEV.GE.1 )THEN
              KFIELD(1,IVAR,JROCB)=IPTR
              KFIELD(2,IVAR,JROCB)=IPTR+IFLEV-1
              IVAR=IVAR+1
            ENDIF
            IPTR=IPTR+NFLEVG

          ENDIF

          IF(LADER.AND.LDDERR) THEN

!*       2.3      SURFACE PRESSURE
            IF(NPSURF(JROCB).EQ.1) THEN
              IPTR=IPTR-NPTRLL(JROCB)+1
              KFIELD(1,IVAR,JROCB)=IPTR
              KFIELD(2,IVAR,JROCB)=IPTR
              IVAR=IVAR+1
              IPTR=IPTR+NPTRLL(JROCB)-1
            ENDIF
            IPTR=IPTR+1

!*       2.4      PASSIV SCALARS
            DO JV=1,NFPASS
              IF( IFLEV.GE.1 )THEN
                KFIELD(1,IVAR,JROCB)=IPTR
                KFIELD(2,IVAR,JROCB)=IPTR+IFLEV-1
                IVAR=IVAR+1
              ENDIF
              IPTR=IPTR+NFLEVG
            ENDDO

!*       2.5      THERMODYNAMIC VARIABLES
            DO JV=1,IFTHER
              IF( IFLEV.GE.1 )THEN
                KFIELD(1,IVAR,JROCB)=IPTR
                KFIELD(2,IVAR,JROCB)=IPTR+IFLEV-1
                IVAR=IVAR+1
              ENDIF
              IPTR=IPTR+NFLEVG
            ENDDO

          ENDIF

!*       2.6   OROGRAPHY
          IF(LDOROG)THEN
            KFIELD(1,IVAR,JROCB)=IPTR
            KFIELD(2,IVAR,JROCB)=IPTR
            IVAR=IVAR+1
            IPTR=IPTR+1
          ENDIF

        ENDIF


! Update number of variables to be transposed by trltog

        KVAR(JROCB)=IVAR-1

        IF( IVAR-1.GT.KFLEN )THEN
          CALL ABOR1(' SUTRINV : INSUFFICIENT SPACE IN KFIELD')
        ENDIF

      ENDDO

      RETURN
      END SUBROUTINE SUTRINV
