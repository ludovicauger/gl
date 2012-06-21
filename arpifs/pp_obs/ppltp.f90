      SUBROUTINE PPLTP(KPROMA,KSTART,KPROF,KFLEV,
     &                 PRPRESF,PTOUP,PXTOUP,LDCP,PCORIO,
     &                 PRPRES,PRLNPRES,PCP2D)

!**** *PPLTP*    Compute the pressures of the TP level

!      PURPOSE.
!      --------
!           COMPUTE THE PRESSURES OF THE TP LEVEL

!**    INTERFACE.
!      ----------
!           *CALL* PPLTP( ... )

!           EXPLICITE ARGUMENTS.
!           --------------------
!           KPROMA      : horizontal dimension.                     (INPUT)
!           KSTART      : start of work.                            (INPUT)
!           KPROF       : depth of work.                            (INPUT)
!           KFLEV       : number of input pressure levels.          (INPUT)
!           PRPRESF(kproma,kflev) : model full level pressures.     (INPUT)
!           PTOUP(kproma,kflev)   : TP.                             (INPUT)
!           PXTOUP      : value of the TP level.                    (INPUT)
!           LDCP        : .true. if post-proc of tropo folding     (INPUT)
!           PCORIO      : Coriolis parameter                       (input)
!           PRPRES(kproma)    : pressures of the TP level.         (OUTPUT)
!           PRLNPRES(kproma)  : ln-pressure of the TP level.       (OUTPUT)
!           PCP2D       : tropopause folding                (OUTPUT)


!      EXTERNALS.
!      ----------
!           NONE

!      AUTHOR.
!      -------
!           C. PERIARD        aviateur

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 1992
!        Modified : 95-01-05 Thierry bergot (search between the lowest level
!                   and a given upper level

!      -----------------------------------------------------------------

      IMPLICIT LOGICAL (L)
      REAL PRPRESF(KPROMA,KFLEV)
      REAL PTOUP(KPROMA,KFLEV)
      REAL PRPRES(KPROMA)
      REAL PRLNPRES(KPROMA)
      REAL PCORIO(KPROMA)
      REAL PCP2D(KPROMA)

      REAL ZPVPLUS(KPROMA,KFLEV)

!      -----------------------------------------------------------------


      ZSECUR=1.E-10
      ILEVSEC = 5

!     Correct southern hemisphere negative values
      DO JLEV = 1, KFLEV
        DO JROF = KSTART, KPROF
          ZPVPLUS(JROF,JLEV) = SIGN(1.,PCORIO(JROF))*PTOUP(JROF,JLEV)
        ENDDO
      ENDDO

      IF (LDCP) THEN
        DO JL=KSTART,KPROF
          INBLEV = KFLEV - 1
          ILEV=ISRCHFLT(INBLEV,ZPVPLUS(JL,2),KPROMA,PXTOUP)
          ILEV = ILEV + 1
          ILEVI=MAX(ILEV,ILEVSEC)
          IF (ILEVI.EQ.1 .OR. ILEVI.GE.KFLEV+1) THEN
            ILEVI=MIN(ILEVI,KFLEV)
            PRPRES(JL)=PRPRESF(JL,ILEVI)
            PRLNPRES(JL)=LOG(PRPRES(JL))
          ELSE
            ZQNN=MAX(ZPVPLUS(JL,ILEVI-1)-ZPVPLUS(JL,ILEVI),ZSECUR)
            PRPRES(JL)=(PRPRESF(JL,ILEV-1)-PRPRESF(JL,ILEV))*
     &                 (PXTOUP-ZPVPLUS(JL,ILEVI))/ZQNN
     &                 + PRPRESF(JL,ILEVI)
            PRPRES(JL)=MAX(PRPRES(JL),PRPRESF(JL,ILEVSEC))
            PRLNPRES(JL)=LOG(PRPRES(JL))
          ENDIF
          ILEFLEV = MAX(1,KFLEV-ILEV)
          ILEV2=ISRCHFGE(ILEFLEV,ZPVPLUS(JL,ILEV),KPROMA,PXTOUP)
          IF (ILEV2.GE.ILEFLEV+1) THEN
            PCP2D(JL)=0.
          ELSE
            PCP2D(JL)=1.
          ENDIF
        ENDDO
      ELSE
        DO JL=KSTART,KPROF
          INBLEV = KFLEV-ILEVSEC+1
          ILEV=ISRCHFLT(INBLEV,ZPVPLUS(JL,ILEVSEC),KPROMA,PXTOUP)
          ILEV = ILEV+ILEVSEC-1
          ILEV=MAX(ILEV,ILEVSEC)
          IF (ILEV.EQ.ILEVSEC .OR. ILEV.GE.KFLEV+1) THEN
            ILEV=MIN(ILEV,KFLEV)
            PRPRES(JL)=PRPRESF(JL,ILEV)
            PRLNPRES(JL)=LOG(PRPRES(JL))
          ELSE
            ZQNN=MAX(ZPVPLUS(JL,ILEV-1)-ZPVPLUS(JL,ILEV),ZSECUR)
            PRPRES(JL)=(PRPRESF(JL,ILEV-1)-PRPRESF(JL,ILEV))*
     &                 (PXTOUP-ZPVPLUS(JL,ILEV))/ZQNN
     &                 + PRPRESF(JL,ILEV)
            PRPRES(jl)=MAX(PRPRES(JL),PRPRESF(JL,ILEVSEC))
            PRLNPRES(JL)=LOG(PRPRES(JL))
          ENDIF
        ENDDO
      ENDIF

!     -----------------------------------------------------------------

      RETURN
      END SUBROUTINE PPLTP


