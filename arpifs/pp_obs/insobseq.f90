      SUBROUTINE INSOBSEQ(
     &  KPROMBMP  ,KOBNUM    ,KOBTYP    ,KOBNUMA   ,LDMVO5   ,
     &  PSLUMP    ,PSLVMP    ,PSLTMP    ,PSLQMP    ,PSLO3MP  ,
     &  PSLCLWMP  ,PSLCIWMP  ,PSLCCMP   ,PSLEZMP   ,PSLEHMP  ,
     &  PSLSPMP   ,PSLESTMP  ,
     &  PSLTSMP   ,PSLWSMP   ,PSLSNMP   ,PSLZ0MP   ,PSLWLMP  ,
     &  PSLCORIMP ,PSLALBEMP ,PSLEMISMP ,PSLLSMAMP ,
     &  PSLVEGEMP ,PSLPRWAMP ,PSLPRSNMP ,PSLARGMP  ,PSLSABMP ,
     &  PSLHVMP   ,PSLZ0HMP  ,PSLOROGMP ,PSLDLMP   ,PSLDMMP  ,
     &  PSLXTSMP  ,PSLXWSMP  ,PSLXWPMP  ,PSLXSNMP  ,PSLXTPMP )

!**** *INSOBSEQ* - Put obs.eq. into GOMU etc.

!     Purpose :  Insert the interpolated obs equivelants into the
!     -------    appropriate arrays

!     Interface : CALL INSOBSEQ(..)
!     ---------  

!       Explicit arguments : KPROMBMP = number of observations 
!       ------------------   KOBNUM(KPROMBMP) = obs indices
!                            KOBTYP(KPROMBMP) = obs types

!       Implicit arguments : 
!       ------------------  
!          Output : GOMU, GOMV, etc arrays in common YOMMVO
!                   EMMZ, EMMH, etc arrays in common QARBUR (CANARI only)

!     Externals : None. Called from OBSHOR.
!     ---------

!     Method : Copy exactly the arrays as they have been filled in SLINT.
!     ------

!     Author : Mats Hamrud
!     ------

!     Modifications :
!     -------------
!       Original    95-12-08
!       E.Andersson 96-07-08  Fujitsu vectorisation
!       B. Urban    97-02-22  Added PSLXTS,PSLXWS,PSLXWP,PSLXSN,PSLXTP and
!                               PSLXTSMP,PSLXWSMP,PSLXWPMP,PSLXSNMP,PSLXTPMP
!                              (surface climatology for Canari)
!       F.Taillefer 97-06-02  Adds DL and DM arrays
!       F.Taillefer 97-10-10  Adds model errors arrays
!       E.Andersson 97-11-08  Introduce O3 and CIW. Flexible GOM arrays.
!       J.N Thepaut 98-03-03  Avoid filling LS mask with 0 in case of .lobstl.
!       D. Paradis  98-03-05  Add CANARI with LMESSP=.T. case
!       F.Taillefer 98-07-10  Suppress previous mod (cause done in MPOBSEQ)
!    -------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMCT0   , ONLY : LCANARI  ,LCASIG
      USE YOMMVO   , ONLY :
     &            GOMU     ,GOMV     ,GOMT     ,GOMQ     ,GOMO3    ,
     &            GOMCLW   ,GOMCIW   ,GOMCC    ,
     &            GOMU5    ,GOMV5    ,GOMT5    ,GOMQ5    ,GOMO35   ,
     &            GOMCLW5  ,GOMCIW5  ,GOMCC5   ,
     &            GOSP     ,GOSTS    ,
     &            GOSWS    ,GOSSN    ,GOSZ0    ,GOSWL    ,
     &            GOSP5    ,GOSTS5   ,
     &            GOSWS5   ,GOSSN5   ,GOSZ05   ,GOSWL5   ,
     &            GSMU     ,GSMV     ,GSMT     ,GSMQ     ,GSMO3    ,
     &            GSMCLW   ,GSMCIW   ,GSMCC    ,
     &            GSMU5    ,GSMV5    ,GSMT5    ,GSMQ5    ,GSMO35   ,
     &            GSMCLW5  ,GSMCIW5  ,GSMCC5   ,
     &            GSSP     ,GSSTS    ,GSSWS    ,
     &            GSSSN    ,GSSZ0    ,GSSWL    ,GSSUL    ,GSSVL    ,
     &            GSSP5    ,GSSTS5   ,GSSWS5   ,
     &            GSSSN5   ,GSSZ05   ,GSSWL5   ,GSSUL5   ,GSSVL5   ,
     &            GSCU     ,GSCV     ,GSCT     ,GSCQ     ,
     &            GSCPS    ,GSCTS    ,GSCZ0    ,
     &            GSCU5    ,GSCV5    ,GSCT5    ,GSCQ5    ,
     &            GSCPS5   ,GSCTS5   ,GSCZ05   ,
     &            LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,LGOMO3   ,
     &            LGOMCLW  ,LGOMCIW  ,LGOMCC   ,
     &            LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ    ,LGSMO3   ,
     &            LGSMCLW  ,LGSMCIW  ,LGSMCC
      USE YOMPHY   , ONLY : LSOLV
      USE YOMVRTL  , ONLY : LOBSTL
      USE YOMCTOBS , ONLY : ECALBE   ,ECCORI   ,ECEMIS   ,ECLSMA   ,
     &            ECOROG   ,ECVEGE   ,ECPRWA   ,ECPRSN   ,ECARG    ,
     &            ECSAB    ,ECHV     ,ECZ0H    ,ECDL     ,ECDM     ,
     &            ECCLITS  ,ECCLITP  ,ECCLIWS  ,ECCLIWP  ,ECCLISN
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NPAOB    ,NSCATT
      USE QARBUR   , ONLY : EMMZ     ,EMMH     ,EMMST

      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN) ::  KOBNUM  (KPROMBMP)
      INTEGER, INTENT(IN) ::  KOBTYP  (KPROMBMP)
      INTEGER, INTENT(IN) ::  KOBNUMA (KPROMBMP)
      LOGICAL, INTENT(IN) ::  LDMVO5

      REAL, INTENT(IN) :: PSLUMP    (KPROMBMP,NFLEVG)
      REAL, INTENT(IN) :: PSLVMP    (KPROMBMP,NFLEVG)
      REAL, INTENT(IN) :: PSLTMP    (KPROMBMP,NFLEVG)
      REAL, INTENT(IN) :: PSLQMP    (KPROMBMP,NFLEVG)
      REAL, INTENT(IN) :: PSLO3MP   (KPROMBMP,NFLEVG)
      REAL, INTENT(IN) :: PSLEZMP   (KPROMBMP,NFLEVG)
      REAL, INTENT(IN) :: PSLEHMP   (KPROMBMP,NFLEVG)
      REAL, INTENT(IN) :: PSLESTMP  (KPROMBMP)
      REAL, INTENT(IN) :: PSLSPMP   (KPROMBMP)
      REAL, INTENT(IN) :: PSLOROGMP (KPROMBMP)
      REAL, INTENT(IN) :: PSLTSMP   (KPROMBMP)
      REAL, INTENT(IN) :: PSLWSMP   (KPROMBMP)
      REAL, INTENT(IN) :: PSLSNMP   (KPROMBMP)
      REAL, INTENT(IN) :: PSLZ0MP   (KPROMBMP)
      REAL, INTENT(IN) :: PSLWLMP   (KPROMBMP)
      REAL, INTENT(IN) :: PSLDLMP   (KPROMBMP)
      REAL, INTENT(IN) :: PSLDMMP   (KPROMBMP)
      REAL, INTENT(IN) :: PSLCORIMP (KPROMBMP)
      REAL, INTENT(IN) :: PSLALBEMP (KPROMBMP)
      REAL, INTENT(IN) :: PSLEMISMP (KPROMBMP)
      REAL, INTENT(IN) :: PSLLSMAMP (KPROMBMP)
      REAL, INTENT(IN) :: PSLVEGEMP (KPROMBMP)
      REAL, INTENT(IN) :: PSLPRWAMP (KPROMBMP)
      REAL, INTENT(IN) :: PSLPRSNMP (KPROMBMP)
      REAL, INTENT(IN) :: PSLARGMP  (KPROMBMP)
      REAL, INTENT(IN) :: PSLSABMP  (KPROMBMP)
      REAL, INTENT(IN) :: PSLHVMP   (KPROMBMP)
      REAL, INTENT(IN) :: PSLZ0HMP  (KPROMBMP)
      REAL, INTENT(IN) :: PSLCLWMP  (KPROMBMP,NFLEVG)
      REAL, INTENT(IN) :: PSLCIWMP  (KPROMBMP,NFLEVG)
      REAL, INTENT(IN) :: PSLCCMP   (KPROMBMP,NFLEVG)
      REAL, INTENT(IN) :: PSLXTSMP  (KPROMBMP)
      REAL, INTENT(IN) :: PSLXWSMP  (KPROMBMP)
      REAL, INTENT(IN) :: PSLXWPMP  (KPROMBMP)
      REAL, INTENT(IN) :: PSLXSNMP  (KPROMBMP)
      REAL, INTENT(IN) :: PSLXTPMP  (KPROMBMP)

#include "fcobs.h"

!    -------------------------------------------------------------------

      DO JOBS = 1 , KPROMBMP
        ITYP = KOBTYP(JOBS)
        INUM = KOBNUM(JOBS)

!*          1.2. Copy model upper-air variables

        IF (ITYP.EQ.NSYNOP .OR. ITYP.EQ.NAIREP .OR.
     &      ITYP.EQ.NSATOB .OR. ITYP.EQ.NDRIBU .OR.
     &      ITYP.EQ.NTEMP  .OR. ITYP.EQ.NPILOT .OR.
     &      ITYP.EQ.NPAOB  ) THEN
          DO JLEV = 1 , NFLEVG
            IF (LDMVO5) THEN
              IF(LGOMU  ) GOMU5  (JLEV,INUM) = PSLUMP  (JOBS,JLEV)
              IF(LGOMV  ) GOMV5  (JLEV,INUM) = PSLVMP  (JOBS,JLEV)
              IF(LGOMT  ) GOMT5  (JLEV,INUM) = PSLTMP  (JOBS,JLEV)
              IF(LGOMQ  ) GOMQ5  (JLEV,INUM) = PSLQMP  (JOBS,JLEV)
              IF(LGOMO3 ) GOMO35 (JLEV,INUM) = PSLO3MP (JOBS,JLEV)
              IF(LGOMCLW) GOMCLW5(JLEV,INUM) = PSLCLWMP(JOBS,JLEV)
              IF(LGOMCIW) GOMCIW5(JLEV,INUM) = PSLCIWMP(JOBS,JLEV)
              IF(LGOMCC ) GOMCC5 (JLEV,INUM) = PSLCCMP (JOBS,JLEV)
            ELSE  
              IF(LGOMU  ) GOMU  (JLEV,INUM) = PSLUMP  (JOBS,JLEV)
              IF(LGOMV  ) GOMV  (JLEV,INUM) = PSLVMP  (JOBS,JLEV)
              IF(LGOMT  ) GOMT  (JLEV,INUM) = PSLTMP  (JOBS,JLEV)
              IF(LGOMQ  ) GOMQ  (JLEV,INUM) = PSLQMP  (JOBS,JLEV)
              IF(LGOMO3 ) GOMO3 (JLEV,INUM) = PSLO3MP (JOBS,JLEV)
              IF(LGOMCLW) GOMCLW(JLEV,INUM) = PSLCLWMP(JOBS,JLEV)
              IF(LGOMCIW) GOMCIW(JLEV,INUM) = PSLCIWMP(JOBS,JLEV)
              IF(LGOMCC ) GOMCC (JLEV,INUM) = PSLCCMP (JOBS,JLEV)
            ENDIF  
          ENDDO
        ELSEIF (ITYP.EQ.NSATEM) THEN
          DO JLEV = 1 , NFLEVG
            IF (LDMVO5) THEN
              IF(LGSMU  ) GSMU5  (JLEV,INUM) = PSLUMP  (JOBS,JLEV)
              IF(LGSMV  ) GSMV5  (JLEV,INUM) = PSLVMP  (JOBS,JLEV)
              IF(LGSMT  ) GSMT5  (JLEV,INUM) = PSLTMP  (JOBS,JLEV)
              IF(LGSMQ  ) GSMQ5  (JLEV,INUM) = PSLQMP  (JOBS,JLEV)
              IF(LGSMO3 ) GSMO35 (JLEV,INUM) = PSLO3MP (JOBS,JLEV)
              IF(LGSMCLW) GSMCLW5(JLEV,INUM) = PSLCLWMP(JOBS,JLEV)
              IF(LGSMCIW) GSMCIW5(JLEV,INUM) = PSLCIWMP(JOBS,JLEV)
              IF(LGSMCC ) GSMCC5 (JLEV,INUM) = PSLCCMP (JOBS,JLEV)
            ELSE
              IF(LGSMU  ) GSMU  (JLEV,INUM) = PSLUMP  (JOBS,JLEV)
              IF(LGSMV  ) GSMV  (JLEV,INUM) = PSLVMP  (JOBS,JLEV)
              IF(LGSMT  ) GSMT  (JLEV,INUM) = PSLTMP  (JOBS,JLEV)
              IF(LGSMQ  ) GSMQ  (JLEV,INUM) = PSLQMP  (JOBS,JLEV)
              IF(LGSMO3 ) GSMO3 (JLEV,INUM) = PSLO3MP (JOBS,JLEV)
              IF(LGSMCLW) GSMCLW(JLEV,INUM) = PSLCLWMP(JOBS,JLEV)
              IF(LGSMCIW) GSMCIW(JLEV,INUM) = PSLCIWMP(JOBS,JLEV)
              IF(LGSMCC ) GSMCC (JLEV,INUM) = PSLCCMP (JOBS,JLEV)
            ENDIF
          ENDDO
        ENDIF
      ENDDO

!OCL NOVREC
      DO JOBS = 1 , KPROMBMP
        ITYP = KOBTYP(JOBS)
        INUM = KOBNUM(JOBS)

!*          2.2. Copy model surface variables

        IF (ITYP.EQ.NSYNOP .OR. ITYP.EQ.NAIREP .OR.
     &      ITYP.EQ.NSATOB .OR. ITYP.EQ.NDRIBU .OR.
     &      ITYP.EQ.NTEMP  .OR. ITYP.EQ.NPILOT .OR.
     &      ITYP.EQ.NPAOB  ) THEN
          IF (LDMVO5) THEN
            GOSP5 (INUM) = PSLSPMP(JOBS)
            GOSTS5(INUM) = PSLTSMP(JOBS)
            GOSWS5(INUM) = PSLWSMP(JOBS)
            GOSSN5(INUM) = PSLSNMP(JOBS)
            GOSZ05(INUM) = PSLZ0MP(JOBS)
            GOSWL5(INUM) = PSLWLMP(JOBS)
          ELSE  
            GOSP (INUM) = PSLSPMP(JOBS)
            GOSTS(INUM) = PSLTSMP(JOBS)
            GOSWS(INUM) = PSLWSMP(JOBS)
            GOSSN(INUM) = PSLSNMP(JOBS)
            GOSZ0(INUM) = PSLZ0MP(JOBS)
            GOSWL(INUM) = PSLWLMP(JOBS)
          ENDIF  
        ELSEIF (ITYP.EQ.NSATEM) THEN
          IF (LDMVO5) THEN
            IF(.NOT.LGSMU) GSSUL5(INUM) = PSLUMP (JOBS,NFLEVG)
            IF(.NOT.LGSMV) GSSVL5(INUM) = PSLVMP (JOBS,NFLEVG)
            GSSP5 (INUM) = PSLSPMP(JOBS)
            GSSTS5(INUM) = PSLTSMP(JOBS)
            GSSWS5(INUM) = PSLWSMP(JOBS)
            GSSSN5(INUM) = PSLSNMP(JOBS)
            GSSZ05(INUM) = PSLZ0MP(JOBS)
            GSSWL5(INUM) = PSLWLMP(JOBS)
          ELSE  
            IF(.NOT.LGSMU) GSSUL(INUM) = PSLUMP (JOBS,NFLEVG)
            IF(.NOT.LGSMV) GSSVL(INUM) = PSLVMP (JOBS,NFLEVG)
            GSSP (INUM) = PSLSPMP(JOBS)
            GSSTS(INUM) = PSLTSMP(JOBS)
            GSSWS(INUM) = PSLWSMP(JOBS)
            GSSSN(INUM) = PSLSNMP(JOBS)
            GSSZ0(INUM) = PSLZ0MP(JOBS)
            GSSWL(INUM) = PSLWLMP(JOBS)
          ENDIF  
        ELSEIF (ITYP.EQ.NSCATT) THEN
          IF (LDMVO5) THEN
            GSCU5 (INUM) = PSLUMP (JOBS,NFLEVG)
            GSCV5 (INUM) = PSLVMP (JOBS,NFLEVG)
            GSCT5 (INUM) = PSLTMP (JOBS,NFLEVG)
            GSCQ5 (INUM) = PSLQMP (JOBS,NFLEVG)
            GSCPS5(INUM) = PSLSPMP(JOBS)
            GSCTS5(INUM) = PSLTSMP(JOBS)
            GSCZ05(INUM) = PSLZ0MP(JOBS)
          ELSE  
            GSCU (INUM) = PSLUMP (JOBS,NFLEVG)
            GSCV (INUM) = PSLVMP (JOBS,NFLEVG)
            GSCT (INUM) = PSLTMP (JOBS,NFLEVG)
            GSCQ (INUM) = PSLQMP (JOBS,NFLEVG)
            GSCPS(INUM) = PSLSPMP(JOBS)
            GSCTS(INUM) = PSLTSMP(JOBS)
            GSCZ0(INUM) = PSLZ0MP(JOBS)
          ENDIF  
        ENDIF

      ENDDO

!OCL NOVREC
      DO JOBS = 1 , KPROMBMP
        INUMA = KOBNUMA(JOBS)
        IF(LDMVO5.OR..NOT.LOBSTL) THEN
          ECOROG(INUMA) = PSLOROGMP(JOBS)
          ECCORI(INUMA) = PSLCORIMP(JOBS)
          ECALBE(INUMA) = PSLALBEMP(JOBS)
          ECEMIS(INUMA) = PSLEMISMP(JOBS)
          ECLSMA(INUMA) = PSLLSMAMP(JOBS)
          ECVEGE(INUMA) = PSLVEGEMP(JOBS)
          ECDL  (INUMA) = PSLDLMP  (JOBS)
          ECDM  (INUMA) = PSLDMMP  (JOBS)
        ENDIF

        IF (LCASIG) THEN
          DO JLEV=1,NFLEVG
            EMMZ(JLEV,INUMA) = PSLEZMP(JOBS,JLEV)
            EMMH(JLEV,INUMA) = PSLEHMP(JOBS,JLEV)
          ENDDO
          EMMST(INUMA) = PSLESTMP(JOBS)
        ENDIF

!      Precipitations and surface climatology for Canari
        IF (LCANARI) THEN
          ECPRWA(INUMA) = PSLPRWAMP(JOBS)
          ECPRSN(INUMA) = PSLPRSNMP(JOBS)
          ECCLITS(INUMA) = PSLXTSMP(JOBS)
!          ECCLIWS(INUMA) = PSLXWSMP(JOBS)
!          ECCLIWP(INUMA) = PSLXWPMP(JOBS)
          ECCLISN(INUMA) = PSLXSNMP(JOBS)
!          ECCLITP(INUMA) = PSLXTPMP(JOBS)
        ENDIF
        IF (LSOLV) THEN
          ECARG (INUMA) = PSLARGMP (JOBS)
          ECSAB (INUMA) = PSLSABMP (JOBS)
          ECHV  (INUMA) = PSLHVMP  (JOBS)
          ECZ0H (INUMA) = PSLZ0HMP (JOBS)
        ENDIF
      ENDDO    

!    -------------------------------------------------------------------
      RETURN
      END SUBROUTINE INSOBSEQ
