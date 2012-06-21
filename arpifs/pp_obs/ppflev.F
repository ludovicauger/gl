      SUBROUTINE PPFLEV(KPROMA,KSTART,KPROF,KFLEV,KLEVP,
     &                  PRPRES,PRPRESH,PRPRESF,
     &                  KLEVB,LDBELO,LDBELS,LDBLOW,LDBLES)

!**** *PPFLEV* - FIND PRESSURE LEVEL UNDER SPECIFIED PRESSURES

!     PURPOSE.
!     --------
!       FINDS THE POINTER TO THE INPUT GRID LEVEL BELOW (HIGHER NUMBER)
!       THE SPECIFIED PRESSURES WE WANT TO INTERPOLATE TO.
!       FLAGS POINTS OUT OF RANGE OF INPUT GRID LEVELS.

!**   INTERFACE.
!     ----------
!        *CALL* *PPFLEV(KPROMA,KSTART,KPROF,KFLEV,KLEVP,
!                       PRPRES,PRPRESH,PRPRESF,
!                       KLEVB,LDBELO,LDBELS,LDBLOW,LDBLES)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT)
!        KSTART                    - START OF WORK.                    (INPUT)
!        KPROF                     - DEPTH OF WORK.                    (INPUT)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT)
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS  (INPUT)
!        PRPRES(KPROMA,KLEVP)       - POST-PROCESSING LEVEL PRESSURES.  (INPUT)
!        PRPRESH(KPROMA,0:KFLEV)    - INPUT HALF LEVEL PRESSURES        (INPUT)
!        PRPRESF(KPROMA,KFLEV)      - INPUT FULL LEVEL PRESSURES        (INPUT)

!        KLEVB(KPROMA,KLEVP,NPPM)  - INPUT LEVEL BELOW PRPRES           (OUTPUT)
!        LDBELO(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     LOWEST (FULL) MODEL LEVEL        (OUTPUT)
!        LDBELS(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     MODEL SURFACE                    (OUTPUT)
!        LDBLOW(KLEVP)             - .TRUE. IF LDBELO(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.               (OUTPUT)
!        LDBLES(KLEVP)             - .TRUE. IF LDBELS(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.               (OUTPUT)

!        IMPLICIT ARGUMENTS :  NONE.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.  NONE
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD AND PHILIPRE COURTIER  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-01-25
!     Erik Andersson 97-10-20 : Change to using F90 ANY-intrinsic
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NPPM

      IMPLICIT LOGICAL (L)

      REAL PRPRES(KPROMA,KLEVP)
      REAL PRPRESH(KPROMA,0:KFLEV)
      REAL PRPRESF(KPROMA,KFLEV)
      INTEGER KLEVB(KPROMA,KLEVP,NPPM)
      LOGICAL LDBELO(KPROMA,KLEVP)
      LOGICAL LDBELS(KPROMA,KLEVP)
      LOGICAL LDBLOW(KLEVP)
      LOGICAL LDBLES(KLEVP)

!     ------------------------------------------------------------------

!*       1.    FIND INPUT GRID LEVELS BELOW OUTPUT GRID LEVELS.
!              ------------------------------------------------


!*       1.1   FIND HALF AND FULL LEVEL BELOW SPECIFIED PRESSURE.

      KLEVB(:,:,1)=KFLEV
      DO JLEV=1,KFLEV-1
        DO JLEVP=1,KLEVP
          DO JL=KSTART,KPROF
            IF(PRPRESH(JL,JLEV).GT.PRPRES(JL,JLEVP)
     S     .AND. KLEVB(JL,JLEVP,1).EQ.KFLEV) KLEVB(JL,JLEVP,1)=JLEV
          ENDDO
        ENDDO
      ENDDO

      DO JLEVP=1,KLEVP
        DO JL=KSTART,KPROF
          ILB=KLEVB(JL,JLEVP,1)
          IF ( PRPRESF(JL,ILB)-PRPRES(JL,JLEVP) .GE. 0. ) THEN
            KLEVB(JL,JLEVP,2)=ILB
          ELSE
            KLEVB(JL,JLEVP,2)=ILB+1
          ENDIF
          KLEVB(JL,JLEVP,2)=MIN(KLEVB(JL,JLEVP,2),KFLEV)
          KLEVB(JL,JLEVP,3)=KLEVB(JL,JLEVP,1)
          KLEVB(JL,JLEVP,4)=KLEVB(JL,JLEVP,2)
        ENDDO
      ENDDO

!*       1.4   FLAG VALUES OUTSIDE RANGE OF MODEL LEVELS.

      DO JLEVP=1,KLEVP
        DO JL=KSTART,KPROF
          LDBELO(JL,JLEVP)=PRPRES(JL,JLEVP).GT.PRPRESF(JL,KFLEV)
          LDBELS(JL,JLEVP)=PRPRES(JL,JLEVP).GT.PRPRESH(JL,KFLEV)
        ENDDO
        LDBLOW(JLEVP) = ANY(LDBELO(KSTART:KPROF,JLEVP))
        LDBLES(JLEVP) = ANY(LDBELS(KSTART:KPROF,JLEVP))
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PPFLEV
