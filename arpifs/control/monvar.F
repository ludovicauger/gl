      SUBROUTINE MONVAR(KREFTS,KCANTS,KANATS,KGRATS)

!**** *MONVAR* - Management of the 3-D/4-D VAR  events

!     Purpose.
!     --------
!     Set up the 3-D/4-D VAR events control arrays

!**   Interface.
!     ----------
!        *CALL* *MONVAR(KREFTS,KCANTS,KANATS,KGRATS)

!        Explicit arguments :
!        --------------------
!        KREFTS : ARRAY CONTAINING SIMULATED OBS. EVENTS STEPS
!        KCANTS : ARRAY CONTAINING COMPAR. MODEL-AN EVENTS STEPS
!        KANATS : ARRAY CONTAINING ANALYSIS WRITE-OUT EVENTS
!        KGRATS : ARRAY CONTAINING GRADIENT WRITE-OUT EVENTS

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation (mon oeil !!)

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Documentation ARPEGE  (mon oeil !!)

!     Author.
!     -------
!        Jean-Noel Thepaut  *ECMWF*
!        somewhat based on MONIO written by P.Courtier.
!     Modifications.
!     --------------
!        Original : 91-09-05
!        Modified by Erik Andersson: 91-11-01 AN/GR events added
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NSTART   ,NSTOP
      USE YOMVAR   , ONLY : NREFTS   ,NANATS   ,NGRATS   ,NCANTS   ,
     &            NSIMU    ,NDIAG    ,NFRREF   ,NFRANA   ,NFRCAN   ,
     &            NFRGRA   ,NSIM4DL

      IMPLICIT LOGICAL(L)
      INTEGER KREFTS(0:NSTOP/NFRREF)
      INTEGER KCANTS(0:NSTOP/NFRCAN)
      INTEGER KANATS(0:NSIM4DL/NFRANA),KGRATS(0:NSIM4DL/NFRGRA)

!      -----------------------------------------------------------

!*       1.    Prepare occurences of simulated obs. events.
!              --------------------------------------------

      DO JS=NSTART,NSTOP/NFRREF
        KREFTS(JS)=0
      ENDDO

!*    1.5   SIMULATED OBS. EVENTS

      IF(NREFTS(0).GE.1)THEN
        DO JS=1,NREFTS(0)
          ISS=NREFTS(JS)*NFRREF
          IF(ISS.GE.NSTART.AND.ISS.LE.NSTOP)THEN
            KREFTS(NREFTS(JS))=1
          ENDIF
        ENDDO
      ELSE
        DO JS=NSTART,NSTOP
          IF(MOD(JS,NFRREF).EQ.0)THEN
            KREFTS(JS/NFRREF)=1
          ENDIF
        ENDDO
      ENDIF

!      -----------------------------------------------------------------

!*       2.    Prepare occurences of comparison model-op.analysis events.
!              ----------------------------------------------------------

      DO JS=NSTART,NSTOP/NFRCAN
        KCANTS(JS)=0
      ENDDO

!*    2.5   COMPARISON MODEL-OP.ANALYSIS EVENTS

      IF(NCANTS(0).GE.1)THEN
        DO JS=1,NCANTS(0)
          ISS=NCANTS(JS)*NFRCAN
          IF(ISS.GE.NSTART.AND.ISS.LE.NSTOP)THEN
            KCANTS(NCANTS(JS))=1
          ENDIF
        ENDDO
      ELSE
        DO JS=NSTART,NSTOP
          IF(MOD(JS,NFRCAN).EQ.0)THEN
            KCANTS(JS/NFRCAN)=1
          ENDIF
        ENDDO
      ENDIF

!      -----------------------------------------------------------------

!*       3.    Prepare occurences of ANALYSIS write-outs
!              -----------------------------------------

      DO JS=0,NSIM4DL/NFRANA
        KANATS(JS)=0
      ENDDO

!*    3.5   ANALYSIS WRITE OUT EVENTS

      IF (NANATS(0).GE.1)THEN
        DO JS=1,NANATS(0)
          ISS=NANATS(JS)*NFRANA
          IF (ISS.LE.NSIMU) KANATS(NANATS(JS))=NDIAG
        ENDDO
      ELSE
        DO JS=0,NSIMU
          IF (MOD(JS,NFRANA).EQ.0) KANATS(JS/NFRANA)=NDIAG
        ENDDO
      ENDIF

!      -----------------------------------------------------------------

!*       4.    Prepare occurences of GRADIENT write-outs
!              -----------------------------------------

      DO JS=0,NSIM4DL/NFRGRA
        KGRATS(JS)=0
      ENDDO

!*    3.5   GRADIENT WRITE OUT EVENTS

      IF (NGRATS(0).GE.1)THEN
        DO JS=1,NGRATS(0)
          ISS=NGRATS(JS)*NFRGRA
          IF (ISS.LE.NSIMU) KGRATS(NGRATS(JS))=NDIAG
        ENDDO
      ELSE
        DO JS=0,NSIMU
          IF (MOD(JS,NFRGRA).EQ.0) KGRATS(JS/NFRGRA)=NDIAG
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE MONVAR


