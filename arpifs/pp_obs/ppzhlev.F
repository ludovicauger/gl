      SUBROUTINE PPZHLEV(KPROMA,KSTART,KPROF,KFLEV,KLEVP,
     &                   PRZ,PRGEOPH,PRGEOPF,
     &                   KLEVB,
     &                   LDBELO,LDBELS,LDBLOW,LDBLES)

!**** *PPZHLEV* - FIND PRESSURE LEVEL UNDER SPECIFIED PRESSURES

!     PURPOSE.
!     --------
!       FINDS THE POINTER TO THE INPUT GRID LEVEL BELOW (HIGHER NUMBER)
!       THE SPECIFIED PRESSURES WE WANT TO INTERPOLATE TO.
!       FLAGS POINTS OUT OF RANGE OF INPUT GRID LEVELS.

!**   INTERFACE.
!     ----------
!        *CALL* *PPZHLEV(KPROMA,KSTART,KPROF,KFLEV,KLEVP,
!                       PRZ,PRPRESH,PRPRESF,
!                       KLEVB,
!                       LDBELO,LDBELS,LDBLOW,LDBLES)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT)
!        KSTART                    - START OF WORK.                    (INPUT)
!        KPROF                     - DEPTH OF WORK.                    (INPUT)
!        KFLEV                     - NUMBER OF INPUT LEVELS            (INPUT)
!        KLEVP                     - NUMBER OF OUTPUT LEVELS           (INPUT)
!        PRZ                       - POST-PROCESSING LEVELS            (INPUT)
!        PRGEOPH                   - INPUT HALF LEVEL HEIGHTS          (INPUT)
!        PRGEOPF                   - INPUT FULL LEVEL HEIGHTS          (INPUT)
!        KLEVB                     - INPUT LEVEL BELOW PRZ             (OUTPUT)
!        LDBELO                    - .TRUE. IF PRESSURE IS UNDER
!                                     LOWEST (FULL) MODEL LEVEL        (OUTPUT)
!        LDBELS                    - .TRUE. IF PRESSURE IS UNDER
!                                     MODEL SURFACE                    (OUTPUT)
!        LDBLOW                    - .TRUE. IF LDBELO(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.               (OUTPUT)
!        LDBLES                    - .TRUE. IF LDBELS(J) IS CONTAINING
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

!        D. VASILJEVIC *ECMWF*

!     MODIFICATIONS.
!     --------------
!     Erik Andersson 97-10-20 : Change to using F90 ANY-intrinsic
!     Modified : ??-??-?? J.Latour ?? tidied up by M.Hamrud

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NPPM

      IMPLICIT LOGICAL (L)

      REAL
     & PRZ    (KPROMA,  KLEVP     )
     & ,PRGEOPH(KPROMA,0:KFLEV     )
     & ,PRGEOPF(KPROMA,  KFLEV     )
      INTEGER
     & KLEVB  (KPROMA,  KLEVP,NPPM)
      LOGICAL
     & LDBELO (KPROMA,  KLEVP     )
     & ,LDBELS (KPROMA,  KLEVP     )
     & ,LDBLOW (         KLEVP     )
     & ,LDBLES (         KLEVP     )

      LOGICAL LLEUREKA(KSTART:KPROF,KLEVP)


!     ------------------------------------------------------------------

!*       1.    FIND INPUT GRID LEVELS BELOW OUTPUT GRID LEVELS.
!              ------------------------------------------------


!*       1.1   FIND HALF AND FULL LEVEL BELOW SPECIFIED HEIGHT



!        1.1.0   INITIALISE EUREKA ARRAY

      DO JLEVP=1,KLEVP
        DO JL=KSTART,KPROF
           LLEUREKA( JL,JLEVP )=.FALSE.
        ENDDO
      ENDDO

!*       1.1   FIND HALF AND FULL LEVEL BELOW SPECIFIED PRESSURE.

      DO JLEVP=1,KLEVP
        DO ILEVP=1,KFLEV
          DO JL=KSTART,KPROF
            IF( (PRGEOPH(JL,ILEVP).LT.PRZ   (JL,JLEVP))
     &        .AND.(.NOT.LLEUREKA(JL,JLEVP)) ) THEN
              LLEUREKA(JL,JLEVP)=.TRUE.
              KLEVB(JL,JLEVP,1)=ILEVP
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
          IF(PRGEOPF(JL,ILB)-PRZ(JL,JLEVP) .LE. 0. ) THEN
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
          LDBELO(JL,JLEVP)=PRZ   (JL,JLEVP).LT.PRGEOPF(JL,KFLEV)
          LDBELS(JL,JLEVP)=PRZ   (JL,JLEVP).LT.PRGEOPH(JL,KFLEV)
        ENDDO
        LDBLOW(JLEVP) = ANY(LDBELO(KSTART:KPROF,JLEVP))
        LDBLES(JLEVP) = ANY(LDBELS(KSTART:KPROF,JLEVP))
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PPZHLEV
