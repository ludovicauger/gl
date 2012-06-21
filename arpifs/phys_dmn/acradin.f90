!-----------------------------------------------------------------------
      SUBROUTINE ACRADIN(KIDIA,KFDIA,KLON,KGL1,KGL2,KTDIA,KLEV
!-----------------------------------------------------------------------
!        ENTREES
     &         , KRPROMA
     &         , KMODE , KFLUX , KRAD  , KWORK
     &         , LDLAND
     &         , PALBD , PALBP , PAPRS , PAPRSF, PCCO2 , PNEB
     &         , PQO3  , PAER
     &         , PCCC  , PHCC  , PLCC  , PMCC  , PTCC
     &         , PCLON , PSLON
     &         , PDELP , PEMIS , PGEMU , PMU0  , PQ   , PQSAT
     &         , PQICE , PQLI  , PITM  , PT    , PTS   , PWORK
!        SORTIES
     &         , PEMTD , PEMTU , PTRSO
     &         , PFRTHC, PFRTH , PFRSOC, PFRSO 
! - LOCK ARGUMENTS .
     &         ,         CDLOCK)

!**** *ACRADIN* - GESTION MEMOIRE POUR COMPATIBILITE AVEC FTN STANDARD.

!     Sujet.
!     ------
!     - ROUTINE TAMPON NON PORTABLE : GESTION DE LA MEMOIRE.
!       ALLOCATION DYNAMIQUE DES TABLEAUX LOCAUX DE RADINT.
!     - NON-STANDARD-FORTRAN BUFFER-ROUTINE:
!       RADINT LOCAL FIELDS DYNAMICAL ALLOCATION.

!**   Interface.
!     ----------
!        *CALL* *ACRADIN*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

!-----------------------------------------------------------------------
! NOTA:    LA DOCUMENTATION DES AUTRES VARIABLES EN ENTREE ET(OU) SORTIE
!              EST DANS LE CODE D'APLPAR.
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!              "APLPAR" CODE.
!-----------------------------------------------------------------------

!     Externes.
!     ---------
!        CALL ATRADIN (test d'initialisation des variables)
!        CALL ABOR1 (en cas de variable non initialisee)
!        CALL RADINT (calcul des flux physiques)
!        CALL RADINT15 (calcul des flux physiques : cycle 15 fige)
!        CALL RFMR     (calcul des flux physiques : cycle 15 fige DM)
!        CALL RADDIAG (diagnostics FMR)
!        CALL RADDIAG15 (diagnostics FMR : version figee cycle 15)

!     Methode.
!     --------

!     Auteur.
!     -------
!        94-01, M. Deque.

!     Modifications.
!     --------------
!        94-09, Ph. Dandin - Passage de l'ozone.
!        94-11, Ph. Dandin - Passage des aerosols.
!        95-04, Ph. Dandin - Albedos diffus/direct.
!        95-08, Ph. Dandin - Diagnostics FMR.
!        95-12, Ph. Dandin - Decoupage RADINT/RADDIAG
!        96-06, Th. Lagarde - KIDIA et KFDIA
!        96-08, Ph. Dandin - Les emissivites contiennent les flux LW
!        97-05, M. Deque (d'apres Ph. Dandin) gel de FMR               
!        98-01, M. Deque - mise en place du verrou                     
!        98-07, JPh. Piedelievre - memoire distribuee
!-----------------------------------------------------------------------

      USE YOMPHY   , ONLY : LRAYFM   ,LRAYFM15 
      USE YOMPRAD  , ONLY : NRIMAX
      USE YOMCT0   , ONLY : LMESSP

      IMPLICIT LOGICAL (L)

      LOGICAL LDLAND(KLON)
      CHARACTER*7 CDLOCK
      REAL PEMIS(KLON),PALBD(KLON,2),PALBP(KLON,2)
      REAL PGEMU(KLON),PMU0(KLON)
      REAL PCCO2
      REAL PCCC(KLON),PHCC(KLON),PLCC(KLON),PMCC(KLON)
     &     ,PTCC(KLON)
      REAL PCLON(KLON),PSLON(KLON)
      REAL PTS(KLON)
      REAL PT(KLON,KLEV )
      REAL PDELP(KLON,KLEV )
      REAL PAPRS(KLON,KLEV+1),PAPRSF(KLON,KLEV )
      REAL PQ(KLON,KLEV )    ,PQSAT (KLON,KLEV )
      REAL PQICE(KLON,KLEV)  ,PQLI  (KLON,KLEV )
      REAL PITM(KLON)
      REAL PNEB(KLON,KLEV )
      REAL PQO3(KLON,KLEV)
      REAL PAER(KLON,KLEV,5)
      REAL PWORK(KWORK)

! - 2D (0:KLEV) FLUXES .

! PFRSO      : SHORTWAVE RADIATIVE FLUX.
! PFRTH      : LONGWAVE RADIATIVE FLUX.
      REAL PFRSO(KLON,KLEV+1)
      REAL PFRTH(KLON,KLEV+1)

! - 2D (0:1)
! PFRSOC     : SHORTWAVE CLEAR SKY RADIATIVE FLUX
! PFRTHC     : LONGWAVE CLEAR SKY RADIATIVE FLUX

      REAL PFRTHC(KLON,2)
      REAL PFRSOC(KLON,2)

! Arrays passed between RADINT and RADDIAG

! ZTH        : HALF LEVEL TEMPERATURE
! ZCTRSO     : CLEAR-SKY SHORTWAVE TRANSMISSIVITY
! ZCEMTR     : CLEAR-SKY NET LONGWAVE EMISSIVITY

      REAL ZTH (KLON,KLEV+1)
      REAL ZCTRSO (KLON,2),ZCEMTR (KLON,2)

      REAL ZTRSOD(KLON)

      REAL PEMTD(KLON,KLEV+1),PEMTU(KLON,KLEV+1)
      REAL PTRSO(KLON,KLEV+1)

! Arrays containing PROGNOSTIC OZONE MIXING RATIO for RADINT (ECMWF)
! ZECPO3    : FULL LEVEL PROGNOSTIC OZONE MIXING RATIO 

      REAL  ZECPO3(KLON,KLEV)
!     CHECK RELIABILITY OF INPUT ARGUMENTS.

      IF (CDLOCK.NE.'ACRADIN') CALL ABOR1('ACRADIN:BAD NUMB OF ARGS!')

!  FULL RADIATION COMPUTATIONS

      ISPROMA=0
      DO JGL=KGL1,KGL2
       ISPROMA=ISPROMA+NRIMAX(JGL,1)
      ENDDO

      IF (LRAYFM) THEN
        CALL RADINT
     &   ( KIDIA  , KFDIA , KGL1   , KGL2   , KLON
     &   , KTDIA  , KLEV  , KRPROMA, ISPROMA, KMODE , KFLUX , KRAD
     &   , LDLAND
     &   , PALBD  , PALBP , PAPRS , PAPRSF, PCCO2, PNEB
     &   , PQO3   , PAER
     &   , PCLON  , PSLON
     &   , PDELP  , PEMIS , PGEMU , PMU0  , PQ
     &   , PQSAT  , PQICE , PQLI  , PITM  , PT
     &   , ZECPO3
     &   , PTS    , PWORK , KWORK
     &   , PEMTD  , PEMTU , PTRSO
     &   , ZTH    , ZCTRSO, ZCEMTR, ZTRSOD)
      ELSEIF (LRAYFM15) THEN
        IF (LMESSP) THEN
         CALL RFMR
     &   ( KIDIA  , KFDIA  , KLON , KTDIA, KLEV
     &   , KMODE  , KFLUX , KRAD
     &   , PALBD  , PALBP , PAPRS , PAPRSF, PCCO2, PNEB
     &   , PQO3   , PAER
     &   , PDELP  , PEMIS , PGEMU , PMU0  , PQ   , PQSAT
     &   , PQICE  , PQLI  , PITM  , PT    , PTS
     &   , PEMTD  , PEMTU , PTRSO
     &   , ZTH    , ZCTRSO, ZCEMTR, ZTRSOD
     &   , PFRTHC , PFRTH , PFRSOC, PFRSO)
        ELSE
         CALL RADINT15
     &   ( KIDIA , KFDIA  , KGL1  , KGL2  , KLON , KTDIA, KLEV
     &   , KRPROMA, ISPROMA
     &   , KMODE  , KFLUX , KRAD
     &   , LDLAND
     &   , PALBD  , PALBP , PAPRS , PAPRSF, PCCO2, PNEB
     &   , PQO3   , PAER
     &   , PCLON  , PSLON
     &   , PDELP  , PEMIS , PGEMU , PMU0  , PQ   , PQSAT
     &   , PQICE  , PQLI  , PITM  , PT    , PTS  , PWORK, KWORK
     &   , PEMTD  , PEMTU , PTRSO
     &   , ZTH    , ZCTRSO, ZCEMTR, ZTRSOD)
        ENDIF
      ENDIF

!  PERFORM RADIATION DIAGNOSTICS

      IF (LRAYFM) THEN
        CALL RADDIAG
     &   ( KIDIA , KFDIA , KGL1  , KGL2  , KLON  , KLEV
     &   , LDLAND
     &   , PALBD , PALBP , PAPRS , PAPRSF, PNEB
     &   , PCCC  , PHCC  , PLCC  , PMCC  , PTCC
     &   , PDELP , PEMIS , PGEMU , PMU0  , PITM
     &   , PT    , PTS   , PQICE , PQLI
     &   , PEMTD , PEMTU , PTRSO
     &   , PFRTHC, PFRTH , PFRSOC, PFRSO
     &   , ZTH   , ZCTRSO, ZCEMTR  )
      ELSEIF (LRAYFM15.AND.(.NOT.LMESSP)) THEN
        CALL RADDIAG15
     &   ( KIDIA , KFDIA , KGL1  , KGL2  , KLON  , KLEV
     &   , LDLAND
     &   , PALBD , PALBP , PAPRS , PAPRSF, PNEB
     &   , PCCC  , PHCC  , PLCC  , PMCC  , PTCC
     &   , PDELP , PEMIS , PGEMU , PMU0  , PITM
     &   , PT    , PTS   , PQICE , PQLI
     &   , PEMTD , PEMTU , PTRSO
     &   , PFRTHC, PFRTH , PFRSOC, PFRSO
     &   , ZTH   , ZCTRSO, ZCEMTR  )
      ENDIF

      RETURN
      END SUBROUTINE ACRADIN
