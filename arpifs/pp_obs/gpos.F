      SUBROUTINE GPOS(CDCONF,KST,KEND,PTT0,PSPT0,POROG,PFPTS0)


      USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
      USE YOMGEM   , ONLY : VBH      ,VAH
      USE YOMDYN   , ONLY : NLOSP

#ifdef DOC

!**** *GPOS*  - GROUND POST-PROCESSING - FULL POS

!     PURPOSE.
!     --------
!        To save in grid-point arrays the spectral fields that will be needed
!        for post-processing on height levels above an outside orography

!**   INTERFACE.
!     ----------
!       *CALL* *GPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!               INPUT :
!               ------
!        CDCONF    : configuration of work
!        KST,KEND  : first and last column of computations
!        PTT0      : temperature       time t
!        PSPT0     : surface pressure  time t
!        POROG     : Orography
!               OUTPUT :
!               -------
!        PFPTS0    : Surface temperature based on standard atmosp.

!        IMPLICIT ARGUMENTS
!        --------------------
!               YOMFPT0

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL   : 94-04-08
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)


      CHARACTER*1 CDCONF

      REAL    PTT0(NPROMA,NFLEVG), PSPT0(NPROMA)
      REAL    POROG(NPROMA), PFPTS0(NPROMA)

      REAL    ZTSTAR(NPROMA)
      REAL    ZPRESH(NPROMA,0:NFLEVG), ZPRESF(NPROMA,NFLEVG)

!     ZPRESH, ZPRESF : HALF LEVEL, FULL LEVEL PRESSURES

!     ------------------------------------------------------------------
!*       1.    COMPUTE SURFACE TEMPERATURE
!              ----------------------------

      IF (NLOSP.EQ.0) THEN
        DO JROF=KST,KEND
          ZPRESH(JROF,NFLEVG)=EXP(PSPT0(JROF))
        ENDDO
      ELSE
        DO JROF=KST,KEND
          ZPRESH(JROF,NFLEVG)=PSPT0(JROF)
        ENDDO
      ENDIF
      CALL GPPRE(NPROMA,KST,KEND,NFLEVG,VAH,VBH,ZPRESH,ZPRESF)
      CALL CTSTAR(NPROMA,KST,KEND,PTT0(1,NFLEVG-1),ZPRESH(1,NFLEVG),
     &            ZPRESF(1,NFLEVG-1),POROG,ZTSTAR,PFPTS0)
!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE GPOS
