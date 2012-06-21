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
!     Mike O'Neill  98-03-16  Vectorised for Fujitsu VPP performance
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NPPM

      IMPLICIT  NONE

      INTEGER, INTENT(IN) :: KPROMA,KLEVP,KFLEV,KSTART,KPROF
      REAL, INTENT(IN), DIMENSION(KPROMA,KLEVP) :: PRPRES
      REAL, INTENT(IN), DIMENSION(KPROMA,0:KFLEV) :: PRPRESH
      REAL, INTENT(IN), DIMENSION(KPROMA,  KFLEV) :: PRPRESF
      INTEGER, INTENT(OUT), DIMENSION(KPROMA,KLEVP,NPPM) :: KLEVB
      LOGICAL, INTENT(OUT), DIMENSION(KPROMA,KLEVP) :: LDBELO,LDBELS
      LOGICAL, INTENT(OUT), DIMENSION(KLEVP) :: LDBLOW,LDBLES

      INTEGER ILB,JLEV,JLEVP,JL
      LOGICAL LLEUREKA(KSTART:KPROF,KLEVP)


!     ------------------------------------------------------------------

!*       1.    FIND INPUT GRID LEVELS BELOW OUTPUT GRID LEVELS.
!              ------------------------------------------------

!        1.0   INITIALISE EUREKA ARRAY

      DO JLEVP=1,KLEVP
        DO JL=KSTART,KPROF
          LLEUREKA( JL,JLEVP )=.FALSE.
        ENDDO
      ENDDO

!*       1.1   FIND HALF AND FULL LEVEL BELOW SPECIFIED PRESSURE.

      DO JLEVP=1,KLEVP
        DO JLEV=1,KFLEV
          DO JL=KSTART,KPROF
            IF( (PRPRESH(JL,JLEV).GT.PRPRES(JL,JLEVP))
     &        .AND.(.NOT.LLEUREKA(JL,JLEVP)) ) THEN
              LLEUREKA(JL,JLEVP)=.TRUE.
              KLEVB(JL,JLEVP,1)=JLEV
            ENDIF
          ENDDO
        ENDDO
        DO JL=KSTART,KPROF
          IF (.NOT.LLEUREKA(JL,JLEVP)) KLEVB(JL,JLEVP,1)=KFLEV+1
        ENDDO
      ENDDO

      DO JLEVP=1,KLEVP
        DO JL=KSTART,KPROF
          KLEVB(JL,JLEVP,1)=MIN(KLEVB(JL,JLEVP,1),KFLEV)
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

!*       1.2   FLAG VALUES OUTSIDE RANGE OF MODEL LEVELS.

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
