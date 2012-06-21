SUBROUTINE INSOBSEQAD(&
   &KPROMB ,KOBNUM ,KOBTYP ,KOBNUMA ,&
   &PSLU   ,PSLV   ,PSLT   ,PSLQ  ,PSLO3 ,&
   &PSLCLW ,PSLCIW ,PSLCC  ,&
   &PSLSP  ,&
   &PSLDL  ,PSLDM  ,&
   &PSLTS  ,PSLWS  ,PSLSN  ,PSLZ0 ,PSLWL )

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
!     A. Horanyi  99-07-07 : Correction for surface fields using KOBNUMA
!    -------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMMVO   , ONLY :&
            &GOMU     ,GOMV     ,GOMT     ,GOMQ     ,GOMO3    ,&
            &GOMCLW   ,GOMCIW   ,GOMCC    ,&
            &GOSP     ,GOSTS    ,GOSWS    ,&
            &GOSSN    ,GOSZ0    ,GOSWL    ,&
            &GSMU     ,GSMV     ,GSMT     ,GSMQ     ,GSMO3    ,&
            &GSMCLW   ,GSMCIW   ,GSMCC    ,&
            &GSSP     ,GSSTS    ,GSSWS    ,&
            &GSSSN    ,GSSZ0    ,GSSWL    ,GSSUL    ,GSSVL    ,&
            &GSCU     ,GSCV     ,GSCT     ,GSCQ     ,&
            &GSCPS    ,GSCTS    ,GSCZ0    ,&
            &LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,LGOMO3   ,&
            &LGOMCLW  ,LGOMCIW  ,LGOMCC   ,&
            &LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ    ,LGSMO3   ,&
            &LGSMCLW  ,LGSMCIW  ,LGSMCC
USE YOMCTOBS , ONLY : ECDL     ,ECDM
USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,&
            &NTEMP    ,NPILOT   ,NSATEM   ,NPAOB    ,NSCATT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KPROMB




INTEGER_M, INTENT(IN) ::  KOBNUM  (KPROMB)
INTEGER_M, INTENT(IN) ::  KOBTYP  (KPROMB)
INTEGER_M, INTENT(IN) ::  KOBNUMA (KPROMB)

REAL_B, INTENT(OUT) :: PSLU    (KPROMB,NFLEVG)
REAL_B, INTENT(OUT) :: PSLV    (KPROMB,NFLEVG)
REAL_B, INTENT(OUT) :: PSLT    (KPROMB,NFLEVG)
REAL_B, INTENT(OUT) :: PSLQ    (KPROMB,NFLEVG)
REAL_B, INTENT(OUT) :: PSLO3   (KPROMB,NFLEVG)
REAL_B, INTENT(OUT) :: PSLSP   (KPROMB)
REAL_B, INTENT(OUT) :: PSLCLW  (KPROMB,NFLEVG)
REAL_B, INTENT(OUT) :: PSLCIW  (KPROMB,NFLEVG)
REAL_B, INTENT(OUT) :: PSLCC   (KPROMB,NFLEVG)
REAL_B, INTENT(OUT) :: PSLTS   (KPROMB)
REAL_B, INTENT(OUT) :: PSLWS   (KPROMB)
REAL_B, INTENT(OUT) :: PSLSN   (KPROMB)
REAL_B, INTENT(OUT) :: PSLZ0   (KPROMB)
REAL_B, INTENT(OUT) :: PSLWL   (KPROMB)
REAL_B, INTENT(OUT) :: PSLDL   (KPROMB)
REAL_B, INTENT(OUT) :: PSLDM   (KPROMB)

!     LOCAL INTEGER SCALARS
INTEGER_M :: INUM, INUMA, ITYP, J, JOBS


!    -------------------------------------------------------------------

PSLU    (:,:) = _ZERO_
PSLV    (:,:) = _ZERO_
PSLT    (:,:) = _ZERO_
PSLQ    (:,:) = _ZERO_
PSLO3   (:,:) = _ZERO_
PSLSP   (:)   = _ZERO_
PSLCLW  (:,:) = _ZERO_
PSLCIW  (:,:) = _ZERO_
PSLCC   (:,:) = _ZERO_
PSLTS   (:)   = _ZERO_
PSLWS   (:)   = _ZERO_
PSLSN   (:)   = _ZERO_
PSLZ0   (:)   = _ZERO_
PSLWL   (:)   = _ZERO_
PSLDL   (:)   = _ZERO_
PSLDM   (:)   = _ZERO_

DO JOBS = 1,KPROMB
  ITYP = KOBTYP(JOBS)
  INUM = KOBNUM(JOBS)

!*          1. Copy model upper-air variables

  IF (ITYP == NSYNOP .OR. ITYP == NAIREP .OR.&
   &ITYP == NSATOB .OR. ITYP == NDRIBU .OR.&
   &ITYP == NTEMP  .OR. ITYP == NPILOT .OR.&
   &ITYP == NPAOB  ) THEN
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
  ELSEIF (ITYP == NSATEM) THEN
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
  INUMA= KOBNUMA(JOBS)
  IF (ITYP == NSYNOP .OR. ITYP == NAIREP .OR.&
   &ITYP == NSATOB .OR. ITYP == NDRIBU .OR.&
   &ITYP == NTEMP  .OR. ITYP == NPILOT .OR.&
   &ITYP == NPAOB  ) THEN
    PSLSP(JOBS) = GOSP (INUM)
    PSLTS(JOBS) = GOSTS(INUM)
    PSLWS(JOBS) = GOSWS(INUM)
    PSLSN(JOBS) = GOSSN(INUM)
    PSLZ0(JOBS) = GOSZ0(INUM)
    PSLWL(JOBS) = GOSWL(INUM)
  ELSEIF (ITYP == NSATEM) THEN
    IF(.NOT.LGSMU) PSLU (JOBS,NFLEVG) = GSSUL(INUM)
    IF(.NOT.LGSMV) PSLV (JOBS,NFLEVG) = GSSVL(INUM)
    PSLSP(JOBS)       = GSSP (INUM)
    PSLTS(JOBS)       = GSSTS(INUM)
    PSLWS(JOBS)       = GSSWS(INUM)
    PSLSN(JOBS)       = GSSSN(INUM)
    PSLZ0(JOBS)       = GSSZ0(INUM)
    PSLWL(JOBS)       = GSSWL(INUM)
  ELSEIF (ITYP == NSCATT) THEN
    PSLU (JOBS,NFLEVG) = GSCU (INUM)
    PSLV (JOBS,NFLEVG) = GSCV (INUM)
    PSLT (JOBS,NFLEVG) = GSCT (INUM)
    PSLQ (JOBS,NFLEVG) = GSCQ (INUM)
    PSLSP(JOBS)        = GSCPS(INUM)
    PSLTS(JOBS)        = GSCTS(INUM)
    PSLZ0(JOBS)        = GSCZ0(INUM)
  ENDIF
  PSLDL(JOBS)=ECDL(INUMA)
  PSLDM(JOBS)=ECDM(INUMA)
ENDDO

!    -------------------------------------------------------------------
RETURN
END SUBROUTINE INSOBSEQAD
