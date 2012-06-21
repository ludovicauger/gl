      SUBROUTINE INSOBSEQAD(
     &   KPROMB ,KOBNUM ,KOBTYP ,
     &   PSLU   ,PSLV   ,PSLT   ,PSLQ  ,
     &   PSLCLW ,PSLCC  ,
     &   PSLSP  ,
     &   PSLDL  ,PSLDM  ,
     &   PSLTS  ,PSLWS  ,PSLSN  ,PSLZ0 ,PSLWL )

!**** *INSOBSEQAD* - Copy model variables at obs points into trajectory arrays.

!     Purpose : Prepare use of TL and AD of vertical observation operators.
!     -------

!     Interface : CALL INSOBSEQAD (...)
!     ---------

!     Explicit arguments : KPROMB = number of observations processed in SLINT
!     ------------------   KOBNUM(KPROMB) = obs indices
!                          KOBTYP(KPROMB) = obs types

!     Implicit arguments : 
!     ------------------  
!         Input : GOMU, GOMV, etc arrays in common YOMMVO (filled in SLINT)

!     Externals : None. Called from OBSHORAD.
!     ---------

!     Method : Copy exactly the arrays as they have been filled in SLINT.
!     ------

!     Author : Francois Bouttier *ECMWF*
!     ------

!     Modifications :
!     -------------
!     95-12-08 M.Hamrud Original
!     E.Andersson 96-07-08 : Fujitsu vectorisation
!     F.Taillefer 97-06-02 : Adds DL and DM arrays
!    -------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMMVO   , ONLY : GOMU     ,GOMV     ,GOMT     ,GOMQ     ,
     &            GOMCLW   ,GOMCC    ,GOSP     ,GOSTS    ,GOSWS    ,
     &            GOSSN    ,GOSZ0    ,GOSWL    ,GSMT     ,GSMQ     ,
     &            GSMCLW   ,GSMCC    ,GSSP     ,GSSTS    ,GSSWS    ,
     &            GSSSN    ,GSSZ0    ,GSSWL    ,GSSUL    ,GSSVL    ,
     &            GSCU     ,GSCV     ,GSCT     ,GSCQ     ,GSCPS    ,
     &            GSCTS
      USE YOMCTOBS , ONLY : ECDL     ,ECDM
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NPAOB    ,NSCATT

      IMPLICIT LOGICAL(L)


      INTEGER, INTENT(IN) ::  KOBNUM  (KPROMB)
      INTEGER, INTENT(IN) ::  KOBTYP  (KPROMB)

      REAL, INTENT(OUT) :: PSLU    (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLV    (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLT    (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLQ    (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLSP   (KPROMB)
      REAL, INTENT(OUT) :: PSLCLW  (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLCC   (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLTS   (KPROMB)
      REAL, INTENT(OUT) :: PSLWS   (KPROMB)
      REAL, INTENT(OUT) :: PSLSN   (KPROMB)
      REAL, INTENT(OUT) :: PSLZ0   (KPROMB)
      REAL, INTENT(OUT) :: PSLWL   (KPROMB)
      REAL, INTENT(OUT) :: PSLDL   (KPROMB)
      REAL, INTENT(OUT) :: PSLDM   (KPROMB)

!    -------------------------------------------------------------------

      PSLU    (:,:) = 0.0
      PSLV    (:,:) = 0.0
      PSLT    (:,:) = 0.0
      PSLQ    (:,:) = 0.0
      PSLSP   (:)   = 0.0
      PSLCLW  (:,:) = 0.0
      PSLCC   (:,:) = 0.0
      PSLTS   (:)   = 0.0
      PSLWS   (:)   = 0.0
      PSLSN   (:)   = 0.0
      PSLZ0   (:)   = 0.0
      PSLWL   (:)   = 0.0
      PSLDL   (:)   = 0.0
      PSLDM   (:)   = 0.0

      DO JOBS = 1,KPROMB
        ITYP = KOBTYP(JOBS)
        INUM = KOBNUM(JOBS)

!*          1. Copy model upper-air variables

        IF (ITYP.EQ.NSYNOP .OR. ITYP.EQ.NAIREP .OR.
     &      ITYP.EQ.NSATOB .OR. ITYP.EQ.NDRIBU .OR.
     &      ITYP.EQ.NTEMP  .OR. ITYP.EQ.NPILOT .OR.
     &      ITYP.EQ.NPAOB  ) THEN
          DO JLEV=1,NFLEVG
            PSLU  (JOBS,JLEV) = GOMU  (JLEV,INUM)
            PSLV  (JOBS,JLEV) = GOMV  (JLEV,INUM) 
            PSLT  (JOBS,JLEV) = GOMT  (JLEV,INUM) 
            PSLQ  (JOBS,JLEV) = GOMQ  (JLEV,INUM)
            PSLCLW(JOBS,JLEV) = GOMCLW(JLEV,INUM)
            PSLCC (JOBS,JLEV) = GOMCC (JLEV,INUM)
          ENDDO
        ELSEIF (ITYP.EQ.NSATEM) THEN
          DO JLEV=1,NFLEVG
            PSLT  (JOBS,JLEV) = GSMT  (JLEV,INUM)
            PSLQ  (JOBS,JLEV) = GSMQ  (JLEV,INUM)
            PSLCLW(JOBS,JLEV) = GSMCLW(JLEV,INUM)
            PSLCC (JOBS,JLEV) = GSMCC (JLEV,INUM)
          ENDDO
        ENDIF
      ENDDO

!*          2. Copy surface model variables

      DO JOBS = 1,KPROMB
        ITYP = KOBTYP(JOBS)
        INUM = KOBNUM(JOBS)
        IF (ITYP.EQ.NSYNOP .OR. ITYP.EQ.NAIREP .OR.
     &      ITYP.EQ.NSATOB .OR. ITYP.EQ.NDRIBU .OR.
     &      ITYP.EQ.NTEMP  .OR. ITYP.EQ.NPILOT .OR.
     &      ITYP.EQ.NPAOB  ) THEN
          PSLSP(JOBS) = GOSP (INUM)
          PSLTS(JOBS) = GOSTS(INUM)
          PSLWS(JOBS) = GOSWS(INUM)
          PSLSN(JOBS) = GOSSN(INUM)
          PSLZ0(JOBS) = GOSZ0(INUM) 
          PSLWL(JOBS) = GOSWL(INUM)
        ELSEIF (ITYP.EQ.NSATEM) THEN
          PSLU (JOBS,NFLEVG) = GSSUL(INUM)
          PSLV (JOBS,NFLEVG) = GSSVL(INUM)
          PSLSP(JOBS)       = GSSP (INUM)
          PSLTS(JOBS)       = GSSTS(INUM) 
          PSLWS(JOBS)       = GSSWS(INUM)
          PSLSN(JOBS)       = GSSSN(INUM)
          PSLZ0(JOBS)       = GSSZ0(INUM) 
          PSLWL(JOBS)       = GSSWL(INUM)
        ELSEIF (ITYP.EQ.NSCATT) THEN
          PSLU (JOBS,NFLEVG) = GSCU (INUM)
          PSLV (JOBS,NFLEVG) = GSCV (INUM)
          PSLT (JOBS,NFLEVG) = GSCT (INUM)
          PSLQ (JOBS,NFLEVG) = GSCQ (INUM)
          PSLSP(JOBS)       = GSCPS(INUM)
          PSLTS(JOBS)       = GSCTS(INUM)
        ENDIF
        PSLDL(JOBS) = ECDL(INUM)
        PSLDM(JOBS) = ECDM(INUM)

      ENDDO

!    -------------------------------------------------------------------
      RETURN
      END SUBROUTINE INSOBSEQAD
