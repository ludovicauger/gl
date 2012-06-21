      SUBROUTINE INSOBSEQAD(
     &   KPROMB ,KOBNUM ,KOBTYP ,
     &   PSLU   ,PSLV   ,PSLT   ,PSLQ  ,PSLO3 ,
     &   PSLCLW ,PSLCIW ,PSLCC  ,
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
!     E.Andersson 96-07-08 : Introduce O3 and CIW. Flexible GOM arrays.
!    -------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMMVO   , ONLY :
     &            GOMU     ,GOMV     ,GOMT     ,GOMQ     ,GOMO3    ,
     &            GOMCLW   ,GOMCIW   ,GOMCC    ,
     &            GOSP     ,GOSTS    ,GOSWS    ,
     &            GOSSN    ,GOSZ0    ,GOSWL    ,
     &            GSMU     ,GSMV     ,GSMT     ,GSMQ     ,GSMO3    ,
     &            GSMCLW   ,GSMCIW   ,GSMCC    ,
     &            GSSP     ,GSSTS    ,GSSWS    ,
     &            GSSSN    ,GSSZ0    ,GSSWL    ,GSSUL    ,GSSVL    ,
     &            GSCU     ,GSCV     ,GSCT     ,GSCQ     ,
     &            GSCPS    ,GSCTS    ,GSCZ0    ,
     &            LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,LGOMO3   ,
     &            LGOMCLW  ,LGOMCIW  ,LGOMCC   ,
     &            LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ    ,LGSMO3   ,
     &            LGSMCLW  ,LGSMCIW  ,LGSMCC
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
      REAL, INTENT(OUT) :: PSLO3   (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLSP   (KPROMB)
      REAL, INTENT(OUT) :: PSLCLW  (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLCIW  (KPROMB,NFLEVG)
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
      PSLO3   (:,:) = 0.0
      PSLSP   (:)   = 0.0
      PSLCLW  (:,:) = 0.0
      PSLCIW  (:,:) = 0.0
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
          DO J=1,NFLEVG
            IF(LGOMU  ) PSLU  (JOBS,J) = GOMU  (J,INUM)
            IF(LGOMV  ) PSLV  (JOBS,J) = GOMV  (J,INUM) 
            IF(LGOMT  ) PSLT  (JOBS,J) = GOMT  (J,INUM) 
            IF(LGOMQ  ) PSLQ  (JOBS,J) = GOMQ  (J,INUM)
            IF(LGOMO3 ) PSLO3 (JOBS,J) = GOMO3 (J,INUM)
            IF(LGOMCLW) PSLCLW(JOBS,J) = GOMCLW(J,INUM)
            IF(LGOMCIW) PSLCIW(JOBS,J) = GOMCIW(J,INUM)
            IF(LGOMCC ) PSLCC (JOBS,J) = GOMCC (J,INUM)
          ENDDO
        ELSEIF (ITYP.EQ.NSATEM) THEN
          DO J=1,NFLEVG
            IF(LGSMU  ) PSLU  (JOBS,J) = GSMU  (J,INUM)
            IF(LGSMV  ) PSLV  (JOBS,J) = GSMV  (J,INUM) 
            IF(LGSMT  ) PSLT  (JOBS,J) = GSMT  (J,INUM) 
            IF(LGSMQ  ) PSLQ  (JOBS,J) = GSMQ  (J,INUM)
            IF(LGSMO3 ) PSLO3 (JOBS,J) = GSMO3 (J,INUM)
            IF(LGSMCLW) PSLCLW(JOBS,J) = GSMCLW(J,INUM)
            IF(LGSMCIW) PSLCIW(JOBS,J) = GSMCIW(J,INUM)
            IF(LGSMCC ) PSLCC (JOBS,J) = GSMCC (J,INUM)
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
          IF(.NOT.LGSMU) PSLU (JOBS,NFLEVG) = GSSUL(INUM)
          IF(.NOT.LGSMV) PSLV (JOBS,NFLEVG) = GSSVL(INUM)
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
          PSLSP(JOBS)        = GSCPS(INUM)
          PSLTS(JOBS)        = GSCTS(INUM)
          PSLZ0(JOBS)        = GSCZ0(INUM)
        ENDIF
        PSLDL(JOBS) = ECDL(INUM)
        PSLDM(JOBS) = ECDM(INUM)

      ENDDO

!    -------------------------------------------------------------------
      RETURN
      END SUBROUTINE INSOBSEQAD
