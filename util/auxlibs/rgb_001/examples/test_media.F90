      PROGRAM TESTER

!-------------------------------------------------------
! Programme testant le software rgb (Read Grib on BDAP)
!-------------------------------------------------------
!
! Toutes les routines d'extraction sont appelees:
!
! wdugsi, wdugli et wdugln pour connaitre le nombre (et
!       lesquels pour ugli et ugln) de niveaux disponibles
!       dans une fourchette a donner (pour les fichiers en nameliste, une grille
!       un modele, un parametre, un type de niveau donnes)
! wdhniv pour ramener les champs correspondant a une fourchette de
!       niveaux a fournir (pour les fichiers en nameliste, une grille,
!       un modele, une date, une echeance, un parametre
!       et e type de niveau donnes)
! wdhech pour ramener les champs correspondant a une fourchette d'echeances
!       a fournir (pour les fichiers en nameliste, une grille, un modele,
!       une date, un parametre, un type de niveau et un niveau
!       donnes)
! wdhdat pour ramener les champs correspondant a une fourchette de dates
!       a fournir (pour les fichiers en nameliste, une grille, un modele,
!       une echeance, un parametre, un type de niveau et un niveau
!       donnes)
! wdhlis pour ramener les champs correspondant a une liste de [modeles,
!       dates, echeances, parametres, types de niveau, niveaux] a fournir
!       (pour les fichiers en nameliste et une grille donnes)
!
! Mode d'emploi:
!
! 1/ Choisir le nombre de requetes pour chaque routine (JNELIS) sauf pour
!    WDHLIS qui les pose toutes en meme temps, mais JNELIS fois pour faire
!    varier la grille a chacun des JNELIS appels a WDHLIS.
!
! 2/ Choisir le nombre de champs MAXIMAL (JNBCAS) a rapatrier a chacun des
!    appels aux routines (sauf pour WDHLIS pour laquelle ce nb est deja fixe
!    a JNELIS). Il s'agit d'un dimensionnement a priori, on n'est pas oblige
!    de rapatrier JNBCAS a chaque appel par la suite!
!
! 3/ Initialiser les tableaux dimensionnes par JNELIS (nb de requetes):
!
! 3-1/ Definitions communes a chaque appel (moins une, pour la fourchette!)
!    CDGRIL(:), KOPZON(:), KCORSG(6,:) --> grille
!    CDMODL(:)     --> modele
!    KTADAT(4,:)   --> date (AAAA, MM, JJ, HH)
!    PECHEA(:)     --> echeance
!    CDPARM(:)     --> parametre
!    CDTNIV(:)     --> type de niveau
!    KNIVAU(:)     --> niveau

! 3-2/ Definitions propres a un appel particulier (definitions des fourchettes)
!    KNIDEB(:) et KNIFIN(:)  --> niveaux debut/fin
!                                pour wdugsi, wdugli, wdugln et wdhniv
!    ILISTE(:)  --> nombre de niveaux escomptes pour wdugli, wdugln et wdhniv
!                    (ILISTE est dimensionne a JNELIS et ILISTE(*) =< JNBCAS)
!
!    PECHED(:), PECHFI(:) et PECHPA(:)       --> echeances deb/fin/pas (en heures)
!                                                pour wdhech
!    ILISTE(:)  --> nombre de champs escomptes pour wdhech
!                    (ILISTE est dimensionne a JNELIS et ILISTE(*) =< JNBCAS)
!
!    KTADDE(4,:), KTADFI(4,:) et KTADPA(2,:) --> dates deb/fin (AAAA MM JJ mmHH)
!                                                et pas (JJ mmHH) pour wdhdat
!    ILISTE(:)  --> nombre de champs escomptes pour wdhdat
!                    (ILISTE est dimensionne a JNELIS et ILISTE(*) =< JNBCAS)
!    



USE RGB_MODULE

IMPLICIT NONE


!-----------------------------
!  declarations des variables
!-----------------------------

!  JNELIS         Nb de requetes
!  JNBCAS         Nb de cas     
!  WDHECH est appelee JNELIS fois, pour JNBCAS echeances (au max) a chaque fois

INTEGER, PARAMETER :: JNELIS = 6
INTEGER, PARAMETER :: JNBCAS = 16
!
! JPMAXI = MAX(JNELIS,JNBCAS)
! INTEGER, PARAMETER :: JPMAXI = (JNELIS*(JNELIS/JNBCAS)+JNBCAS*(JNBCAS/JNELIS)) / ((JNELIS/JNBCAS)+(JNBCAS/JNELIS)) )
INTEGER, PARAMETER :: JPMAXI = MAX(JNELIS,JNBCAS)

INTEGER (KIND=JPIM) :: KREPON         !  if KREPON=0 in input,
                           !  any encountered error will stop the prg
                           !  if not, an error code will be generated
                           !  in KCODCH in case of error on a
                           !  parameter and KREPON will be negative
                           !  on output. If no error, KREPON will
                           !  contain the number of returned fields
CHARACTER(LEN=JPMAXLGRINA) :: CDGRIL(JNELIS)  ! symbolic name of the grid
INTEGER (KIND=JPIM) :: KOPZON(JNELIS)         ! grid option (entire/sub-grid)
INTEGER (KIND=JPIM) :: KCORSG(6,JNELIS)       ! array describing the possible subgrid
CHARACTER(LEN=JPMAXLMODNA) :: CDMODL(JNELIS)  ! symbolic name of the model
INTEGER (KIND=JPIM) :: KTADAT(4,JNELIS)       ! reference date (AAAA,MM,JJ,HH)
REAL (KIND=JPRB) :: PECHEA(JNELIS)            ! timestep
CHARACTER(LEN=JPMAXLPARNA) :: CDPARM(JNELIS)  ! symbolic name of the parameter
CHARACTER(LEN=JPMAXLLEVNA) :: CDTNIV(JNELIS)  ! symbolic name of the level
INTEGER (KIND=JPIM) :: KNIVAU(JNELIS)         ! value of the asked level
REAL (KIND=JPRB),ALLOCATABLE :: PCHAMP(:,:,:) ! extracted decoded fields
INTEGER (KIND=JPIM) :: KCODCH(JPMAXI)         ! 0 if the field has been extracted
                                              ! -1 if not

! Tester RGB_WDUGLI et RGB_WDUGLN
INTEGER (KIND=JPIM) :: KLINIV(JNBCAS) ! level values list

! Tester RGB_WDHNIV
INTEGER (KIND=JPIM) :: KNIDEB(JNELIS) ! value of the first asked level
INTEGER (KIND=JPIM) :: KNIFIN(JNELIS) ! value of the last asked level

! Tester RGB_WDHDAT
INTEGER (KIND=JPIM) :: KTADDE(4,JNELIS) ! input: first ref date (AAAA,MM,JJ,HH)
INTEGER (KIND=JPIM) :: KTADFI(4,JNELIS) ! input: last  ref date (AAAA,MM,JJ,HH)
INTEGER (KIND=JPIM) :: KTADPA(2,JNELIS) ! input: step between 2 dates (JJ,HH)

! Tester RGB_WDHECH
REAL (KIND=JPRB) :: PECHED(JNELIS)    ! first timestep
REAL (KIND=JPRB) :: PECHFI(JNELIS)    ! last timestep
REAL (KIND=JPRB) :: PECHPA(JNELIS)    ! period between 2 timesteps


INTEGER ILOOP, INOMBR, ITEMP, INELIS, IDILON, IDILAT
INTEGER ILISTE(JNELIS)

!
! INITIALISATION DES "JNELIS" REQUETES
!

KREPON = 1

! PECHEA(1) = 12.+1000.*3.
! CDPARM(1) = 'TMAX'
! CDTNIV(1) = 'HAUTEUR'
! KNIVAU(1) = 2

CDGRIL(1)   = 'EURAT5'
KOPZON(1)   = 0
KCORSG(1,1) = 171
KCORSG(2,1) = 51
KCORSG(3,1) = 41
KCORSG(4,1) = 221
KCORSG(5,1) = 1
KCORSG(6,1) = 1
CDMODL(1)   = 'PA'
KTADAT(1,1) = 2003
KTADAT(2,1) = 6
KTADAT(3,1) = 19
KTADAT(4,1) = 0
PECHEA(1)   = 6.
CDPARM(1)   = 'U'
CDTNIV(1)   = 'HAUTEUR'
KNIVAU(1)   = 10

CDGRIL(2)   = 'EURAT5'
KOPZON(2)   = 0
KCORSG(1,2) = 171
KCORSG(2,2) = 51
KCORSG(3,2) = 41
KCORSG(4,2) = 221
KCORSG(5,2) = 1
KCORSG(6,2) = 1
CDMODL(2)   = 'PA'
KTADAT(1,2) = 2003
KTADAT(2,2) = 6
KTADAT(3,2) = 19
KTADAT(4,2) = 0
PECHEA(2)   = 12.
CDPARM(2)   = 'V'
CDTNIV(2)   = 'HAUTEUR'
KNIVAU(2)   = 10

CDGRIL(3)   = 'EURAT5'
KOPZON(3)   = 0
KCORSG(1,3) = 171
KCORSG(2,3) = 51
KCORSG(3,3) = 41
KCORSG(4,3) = 221
KCORSG(5,3) = 1
KCORSG(6,3) = 1
CDMODL(3)   = 'PA'
KTADAT(1,3) = 2003
KTADAT(2,3) = 6
KTADAT(3,3) = 19
KTADAT(4,3) = 0
PECHEA(3)   = 18.
CDPARM(3)   = 'T'
CDTNIV(3)   = 'HAUTEUR'
KNIVAU(3)   = 2

CDGRIL(4)   = 'EURAT5'
KOPZON(4)   = 0
KCORSG(1,4) = 171
KCORSG(2,4) = 51
KCORSG(3,4) = 41
KCORSG(4,4) = 221
KCORSG(5,4) = 1
KCORSG(6,4) = 1
CDMODL(4)   = 'PA'
KTADAT(1,4) = 2003
KTADAT(2,4) = 6
KTADAT(3,4) = 19
KTADAT(4,4) = 0
PECHEA(4)   = 24.
CDPARM(4)   = 'VV'
CDTNIV(4)   = 'ISOBARE'
KNIVAU(4)   = 700

CDGRIL(5)   = 'EURAT5'
KOPZON(5)   = 0
KCORSG(1,5) = 171
KCORSG(2,5) = 51
KCORSG(3,5) = 41
KCORSG(4,5) = 221
KCORSG(5,5) = 1
KCORSG(6,5) = 1
CDMODL(5)   = 'PA'
KTADAT(1,5) = 2003
KTADAT(2,5) = 6
KTADAT(3,5) = 19
KTADAT(4,5) = 0
PECHEA(5)   = 0.
CDPARM(5)   = 'U'
CDTNIV(5)   = 'ISOBARE'
KNIVAU(5)   = 1000

CDGRIL(6)   = 'EURAT5'
KOPZON(6)   = 0
KCORSG(1,6) = 171
KCORSG(2,6) = 51
KCORSG(3,6) = 41
KCORSG(4,6) = 221
KCORSG(5,6) = 1
KCORSG(6,6) = 1
CDMODL(6)   = 'PA'
KTADAT(1,6) = 2003
KTADAT(2,6) = 6
KTADAT(3,6) = 19
KTADAT(4,6) = 0
PECHEA(6)   = 15.
CDPARM(6)   = 'P'
CDTNIV(6)   = 'SOL'
KNIVAU(6)   = 0

! ------------------
!   TEST de WDUGSI
! ------------------
!
!  Donner la fourchette des niveaux KNIDEB -> KNIFIN

KNIDEB(1) = 0
KNIFIN(1) = 10

KNIDEB(2) = 0
KNIFIN(2) = 10

KNIDEB(3) = 0
KNIFIN(3) = 10

KNIDEB(4) = 0
KNIFIN(4) = 500

KNIDEB(5) = 1000
KNIFIN(5) = 70

KNIDEB(6) = 0
KNIFIN(6) = 10

DO INELIS=1,JNELIS

  KREPON = 1
  CALL WDUGSI(KREPON, CDGRIL(INELIS), CDMODL(INELIS),         &
            & CDPARM(INELIS), CDTNIV(INELIS), KNIDEB(INELIS), &
            & KNIFIN(INELIS), INOMBR)

  print *
  print *
  print *,'-----------------------------------------------'
  print *,'!          TEST   DE   WDUGSI                 !'
  print *,'-----------------------------------------------'
  print *
  print *,'Code retour KREPON = ',KREPON

  IF (KREPON.EQ.-1) STOP

  print *
  print *,'Pour la requete num ',INELIS
  print *,' grille       : ',CDGRIL(INELIS)
  print *,' modele       : ',CDMODL(INELIS)
  print *,' parametre    : ',CDPARM(INELIS)
  print *,' type niv     : ',CDTNIV(INELIS)
  print *
  print *,'WDUGSI a trouve ',INOMBR,' niveaux entre ',KNIDEB(INELIS),' et ',KNIFIN(INELIS)
  print *

ENDDO

! ------------------
!   TEST de WDUGLI
! ------------------
!
!  Donner la fourchette des niveaux KNIDEB -> KNIFIN et
!  le nombre de niveaux escomptes entre KNIDEB et KNIFIN dans ILISTE
!
! ----------- 
!  ATTENTION : ILISTE(*) doit etre inferieur ou egal a JNBCAS (dim de KLINIV)
! ----------- 

ILISTE(1) = 2
ILISTE(2) = 2
ILISTE(3) = 2
ILISTE(4) = 8
ILISTE(5) = 16
ILISTE(6) = 1

DO INELIS=1,JNELIS

  IF (ILISTE(INELIS).GT.JNBCAS) THEN
    print*,'appel a WDUGLI invalide car nb de cas ',ILISTE(INELIS),' > ',JNBCAS
    print*,'pour la requete INELIS = ',INELIS
    print*,'Augmenter JNBCAS dans tester.F90'
    stop
  ENDIF

  KREPON = 1
  CALL WDUGLI(KREPON, CDGRIL(INELIS), CDMODL(INELIS),        &
            & CDPARM(INELIS), CDTNIV(INELIS), KNIDEB(INELIS),&
            & KNIFIN(INELIS), KLINIV, ILISTE(INELIS), INOMBR)

  print *
  print *
  print *,'-----------------------------------------------'
  print *,'!          TEST   DE   WDUGLI                 !'
  print *,'-----------------------------------------------'
  print *
  print *,'Code retour KREPON = ',KREPON

  IF (KREPON.EQ.-1) STOP

  print *
  print *,'Pour la requete num ',INELIS
  print *,' grille       : ',CDGRIL(INELIS)
  print *,' modele       : ',CDMODL(INELIS)
  print *,' parametre    : ',CDPARM(INELIS)
  print *,' type niv     : ',CDTNIV(INELIS)
  print *
  print *,'WDUGLI a trouve ',INOMBR,' niveaux entre ',KNIDEB(INELIS),' et ',KNIFIN(INELIS)
  print *,'   sur les ',ILISTE(INELIS),' demandes.'
  print *,' Liste des niveaux retenus: ',(KLINIV(ILOOP),ILOOP=1,INOMBR)
  print *

ENDDO

! ------------------
!   TEST de WDUGLN
! ------------------
!
!  Donner la fourchette des niveaux KNIDEB -> KNIFIN et
!  le nombre de niveaux escomptes entre KNIDEB et KNIFIN dans ILISTE
!
! ----------- 
!  ATTENTION : ILISTE(*) doit etre inferieur ou egal a JNBCAS (dim de KLINIV)
! ----------- 

DO INELIS=1,JNELIS

  IF (ILISTE(INELIS).GT.JNBCAS) THEN
    print*,'appel a WDUGLN invalide car nb de cas ',ILISTE(INELIS),' > ',JNBCAS
    print*,'pour la requete INELIS = ',INELIS
    print*,'Augmenter JNBCAS dans tester.F90'
    stop
  ENDIF

  KREPON = 1
  CALL WDUGLN(KREPON, CDGRIL(INELIS), KOPZON(INELIS), KCORSG(1:6,INELIS),    &
   &          CDMODL(INELIS), CDPARM(INELIS),CDTNIV(INELIS), KNIDEB(INELIS), &
   &          KNIFIN(INELIS), KLINIV, ILISTE(INELIS), INOMBR)

  print *
  print *
  print *,'-----------------------------------------------'
  print *,'!          TEST   DE   WDUGLN                 !'
  print *,'-----------------------------------------------'
  print *
  print *,'Code retour KREPON = ',KREPON

  IF (KREPON.EQ.-1) STOP

  print *
  print *,'Pour la requete num ',INELIS
  print *,' grille    : ',CDGRIL(INELIS)
  print *,' KOPZON    : ',KOPZON(INELIS)
  write (*,'(''KCORSG : '',6I5)') KCORSG(1:6,INELIS)
  print *,' modele    : ',CDMODL(INELIS)
  print *,' parametre : ',CDPARM(INELIS)
  print *,' type niv  : ',CDTNIV(INELIS)
  print *
  print *,'WDUGLN a trouve ',INOMBR,' niveaux entre ',KNIDEB(INELIS),' et ',KNIFIN(INELIS)
  print *,'   sur les ',ILISTE(INELIS),' demandes.'
  print *,' Liste des niveaux retenus: ',(KLINIV(ILOOP),ILOOP=1,INOMBR)
  print *

ENDDO

! ------------------
!   TEST de WDHNIV
! ------------------
!
!  On utilise les fourchettes definies plus haut pour tester
!  WDUGSI et WDUGLI.

DO INELIS=1,JNELIS

  IF (ILISTE(INELIS).GT.JNBCAS) THEN
    print*,'appel a WDHNIV invalide car nb de cas ',ILISTE(INELIS),' > ',JNBCAS
    print*,'pour la requete INELIS = ',INELIS
    print*,'Augmenter JNBCAS dans tester.F90'
    stop
  ENDIF

  CALL DIMGRILLE(CDGRIL(INELIS), IDILON, IDILAT)
  IF (ALLOCATED(PCHAMP)) DEALLOCATE(PCHAMP)
  ALLOCATE(PCHAMP(IDILON, IDILAT, ILISTE(INELIS)))

  KREPON=1
  KCODCH=-1
  CALL WDHNIV(KREPON, CDGRIL(INELIS), KOPZON(INELIS), KCORSG(:,INELIS),      &
            & CDMODL(INELIS), KTADAT(:,INELIS), PECHEA(INELIS),              &
            & CDPARM(INELIS), CDTNIV(INELIS), KNIDEB(INELIS), KNIFIN(INELIS),&
            & PCHAMP, IDILON, IDILAT, ILISTE(INELIS), KCODCH)

  print *
  print *,'-----------------------------------------------'
  print *,'!          TEST   DE   WDHNIV                 !'
  print *,'-----------------------------------------------'
  print *
  print *,'Code retour KREPON = ',KREPON
  print *
  print *,'Pour la requete num ',INELIS
  print *,' grille : ',CDGRIL(INELIS)
  print *,' KOPZON : ',KOPZON(INELIS)
  write (*,'(''KCORSG : '',6I5)') KCORSG(1:6,INELIS)
  print *,' modele : ',CDMODL(INELIS)
  print *,' date   : ',KTADAT(1:4,INELIS)
  print '(1X,A,F6.0)',' echeance   : ',PECHEA(INELIS)
  print *,' parametre  : ',CDPARM(INELIS)
  print *,' type niv   : ',CDTNIV(INELIS)
  print *
  print *,'WDHNIV a trouve ',KREPON,' niveaux entre ',KNIDEB(INELIS),' et ',KNIFIN(INELIS)
  print *,'  sur les ',ILISTE(INELIS),'demandes.'
  print *

  print *,'PCHAMP(ilon, ilat, iniv) | PCHAMP(1, ipt, iniv) | PCHAMP(ix, iy, iniv)'
  print *,'                                  pour'
  print *,'  lat/lon + Gauss regul. | spectr. + Gauss red. |      SPACEVIEW'
  print *
  do ILOOP = 1,ILISTE(INELIS)
    if (KCODCH(ILOOP).EQ.0 ) then
      ITEMP = MIN (4,IDILON)
      print *,'PCHAMP(1:',ITEMP,',',1,'  ,',ILOOP,') = ',PCHAMP(1:ITEMP,1,ILOOP)
      print *,'PCHAMP(1:',ITEMP,',',2,'  ,',ILOOP,') = ',PCHAMP(1:ITEMP,2,ILOOP)
      print *,'PCHAMP(1:',ITEMP,',',3,'  ,',ILOOP,') = ',PCHAMP(1:ITEMP,3,ILOOP)
      print *,'PCHAMP(1:',ITEMP,',',4,'  ,',ILOOP,') = ',PCHAMP(1:ITEMP,4,ILOOP)
      print *,'PCHAMP(1:',ITEMP,',',IDILAT-3,',',ILOOP,') = ',PCHAMP(1:ITEMP,IDILAT-3,ILOOP)
      print *,'PCHAMP(1:',ITEMP,',',IDILAT-2,',',ILOOP,') = ',PCHAMP(1:ITEMP,IDILAT-2,ILOOP)
      print *,'PCHAMP(1:',ITEMP,',',IDILAT-1,',',ILOOP,') = ',PCHAMP(1:ITEMP,IDILAT-1,ILOOP)
      print *,'PCHAMP(1:',ITEMP,',',IDILAT,',',ILOOP,') = ',PCHAMP(1:ITEMP,IDILAT,ILOOP)
    endif
  enddo
ENDDO

! ------------------
!   TEST de WDHECH
! ------------------
!
!  Donner la fourchette des echeances PECHED -> PECHFI et
!  le pas entre chaque echeance PECHPA.
!  et le nombre d'echeances escomptees dans ILISTE
!
! ----------- 
!  ATTENTION : ILISTE(*) doit etre inferieur ou egal a JNBCAS
! ----------- 

! PECHED = 6.+3000.
! PECHFI = 24.+3000.

PECHED(1) = 0.
PECHFI(1) = 6.
PECHPA(1) = 6.
ILISTE(1) = 2

PECHED(2) = 6.
PECHFI(2) = 6.
PECHPA(2) = 0.
ILISTE(2) = 1

PECHED(3) = 3.
PECHFI(3) =18.
PECHPA(3) =15.
ILISTE(3) = 2

PECHED(4) = 9.
PECHFI(4) =24.
PECHPA(4) =3.
ILISTE(4) = 6

PECHED(5) = 6.
PECHFI(5) = 24.
PECHPA(5) = 6.
ILISTE(5) = 4

PECHED(6) = 3.
PECHFI(6) = 24.
PECHPA(6) = 21.
ILISTE(6) = 2

DO INELIS=1,JNELIS

  IF (ILISTE(INELIS).GT.JNBCAS) THEN
    print*,'appel a WDHECH invalide car nb de cas ',ILISTE(INELIS),' > ',JNBCAS
    print*,'pour la requete INELIS = ',INELIS
    print*,'Augmenter JNBCAS dans tester.F90'
    stop
  ENDIF

  CALL DIMGRILLE(CDGRIL(INELIS), IDILON, IDILAT)
  IF (ALLOCATED(PCHAMP)) DEALLOCATE(PCHAMP)
  ALLOCATE(PCHAMP(IDILON, IDILAT, ILISTE(INELIS)))

  KREPON=1
  KCODCH=-1
  CALL WDHECH(KREPON, CDGRIL(INELIS), KOPZON(INELIS), KCORSG(:,INELIS),      &
            & CDMODL(INELIS), KTADAT(:,INELIS), PECHED(INELIS),              &
            & PECHFI(INELIS), PECHPA(INELIS), CDPARM(INELIS), CDTNIV(INELIS),&
            & KNIVAU(INELIS), PCHAMP, IDILON,                                &
            & IDILAT, ILISTE(INELIS), KCODCH)

  print *
  print *,'-----------------------------------------------'
  print *,'!          TEST   DE   WDHECH                 !'
  print *,'-----------------------------------------------'
  print *
  print *,'Code retour KREPON = ',KREPON
  print *
  print *,'Pour la requete num ',INELIS
  print *,' grille    : ',CDGRIL(INELIS)
  print *,' KOPZON    : ',KOPZON(INELIS)
  write (*,'(''KCORSG : '',6I5)') KCORSG(1:6,INELIS)
  print *,' modele    : ',CDMODL(INELIS)
  print *,' date      : ',KTADAT(1:4,INELIS)
  print *,' parametre : ',CDPARM(INELIS)
  print *,' type niv  : ',CDTNIV(INELIS)
  print *,' niveau    : ',KNIVAU(INELIS)
  print *
  print '(1X,A,I3,A,F6.0,A,F6.0)','WDHECH a trouve ',KREPON,' echeances entre ',PECHED(INELIS),&
      &                           ' et ',PECHFI(INELIS)
  print '(1X,A,F6.0,A,I3,A)','toutes les ',PECHPA(INELIS),'H   sur les ',ILISTE(INELIS),' demandes.'
  print *
  print *,'num d''echeance et valeurs aux pts (lon,lat) = (1,1), (1,5)'
  print *, ' et (',IDILON,',',IDILAT,')'

  do ILOOP = 1,ILISTE(INELIS)
    if (KCODCH(ILOOP).EQ.0 ) print *,ILOOP,'      ',PCHAMP(1,1,ILOOP),&
    &                   PCHAMP(1,5,ILOOP), PCHAMP(IDILON,IDILAT,ILOOP)
  enddo

ENDDO

! ------------------
!   TEST de WDHDAT
! ------------------
!
!  Donner la fourchette des dates KTADDE -> KTADFI
!  le pas entre chaque echeance KTADPA
!  et le nombre de dates escomptees dans ILISTE
!
! -----------
!  ATTENTION : ILISTE(*) doit etre inferieur ou egal a JNBCAS
! -----------

KTADDE(1,1) = 2003   ! AAAA
KTADDE(2,1) = 6      ! MM
KTADDE(3,1) = 19     ! JJ
KTADDE(4,1) = 00     ! HH

KTADFI(1,1) = 2003
KTADFI(2,1) = 6
KTADFI(3,1) = 19
KTADFI(4,1) = 0 

KTADPA(1,1) = 0      ! JJ
KTADPA(2,1) = 0      ! HH

ILISTE(1) = 1


KTADDE(1,2) = 2003   ! AAAA
KTADDE(2,2) = 6      ! MM
KTADDE(3,2) = 19     ! JJ
KTADDE(4,2) = 00     ! HH

KTADFI(1,2) = 2003
KTADFI(2,2) = 6
KTADFI(3,2) = 19
KTADFI(4,2) = 12

KTADPA(1,2) = 0      ! JJ
KTADPA(2,2) = 12     ! HH

ILISTE(2) = 2


KTADDE(1,3) = 2003   ! AAAA
KTADDE(2,3) = 6      ! MM
KTADDE(3,3) = 19     ! JJ
KTADDE(4,3) = 00     ! HH

KTADFI(1,3) = 2003
KTADFI(2,3) = 6
KTADFI(3,3) = 20
KTADFI(4,3) = 0

KTADPA(1,3) = 0      ! JJ
KTADPA(2,3) = 24     ! HH

ILISTE(3) = 2


KTADDE(1,4) = 2003   ! AAAA
KTADDE(2,4) = 6      ! MM
KTADDE(3,4) = 19     ! JJ
KTADDE(4,4) = 00     ! HH

KTADFI(1,4) = 2003
KTADFI(2,4) = 6
KTADFI(3,4) = 19
KTADFI(4,4) = 12

KTADPA(1,4) = 0      ! JJ
KTADPA(2,4) = 12     ! HH

ILISTE(4) = 2


KTADDE(1,5) = 2003   ! AAAA
KTADDE(2,5) = 6      ! MM
KTADDE(3,5) = 19     ! JJ
KTADDE(4,5) = 00     ! HH

KTADFI(1,5) = 2003
KTADFI(2,5) = 6
KTADFI(3,5) = 19
KTADFI(4,5) = 12

KTADPA(1,5) = 0      ! JJ
KTADPA(2,5) = 12     ! HH

ILISTE(5) = 2


KTADDE(1,6) = 2003   ! AAAA
KTADDE(2,6) = 6      ! MM
KTADDE(3,6) = 19     ! JJ
KTADDE(4,6) = 0      ! HH

KTADFI(1,6) = 2003
KTADFI(2,6) = 6
KTADFI(3,6) = 19
KTADFI(4,6) = 15

KTADPA(1,6) = 0      ! JJ
KTADPA(2,6) = 3      ! HH

ILISTE(6) = 6

DO INELIS=1,JNELIS

  IF (ILISTE(INELIS).GT.JNBCAS) THEN
    print*,'appel a WDHDAT invalide car nb de cas ',ILISTE(INELIS),' > ',JNBCAS
    print*,'pour la requete INELIS = ',INELIS
    print*,'Augmenter JNBCAS dans tester.F90'
    stop
  ENDIF

  CALL DIMGRILLE(CDGRIL(INELIS), IDILON, IDILAT)
  IF (ALLOCATED(PCHAMP)) DEALLOCATE(PCHAMP)
  ALLOCATE(PCHAMP(IDILON, IDILAT, ILISTE(INELIS)))

  KREPON=1
  KCODCH=-1
  CALL WDHDAT(KREPON, CDGRIL(INELIS), KOPZON(INELIS), KCORSG(:,INELIS), &
            & CDMODL(INELIS), KTADDE(:,INELIS), KTADFI(:,INELIS),       &
            & KTADPA(:,INELIS), PECHEA(INELIS), CDPARM(INELIS),         &
            & CDTNIV(INELIS), KNIVAU(INELIS), PCHAMP, IDILON,           &
            & IDILAT, ILISTE(INELIS), KCODCH)

  print *
  print *,'-----------------------------------------------'
  print *,'!          TEST   DE   WDHDAT                 !'
  print *,'-----------------------------------------------'
  print *
  print *,'Code retour KREPON = ',KREPON
  print *
  print *,'Pour la requete num ',INELIS
  print *,' grille     : ',CDGRIL(INELIS)
  print *,' KOPZON     : ',KOPZON(INELIS)
  write (*,'(''KCORSG : '',6I5)') KCORSG(1:6,INELIS)
  print *,' modele     : ',CDMODL(INELIS)
  print '(1X,A,F6.0)',' echeance   : ',PECHEA(INELIS)
  print *,' parametre  : ',CDPARM(INELIS)
  print *,' type niv   : ',CDTNIV(INELIS)
  print *,' niveau     : ',KNIVAU(INELIS)
  print *
  print *,'WDHDAT a trouve ',KREPON,' dates entre '
  print *, KTADDE(:,INELIS),' et '
  print *, KTADFI(:,INELIS)
  print *,'toutes les JJ mmHH = ',KTADPA(:,INELIS)
  print *,' sur les ',ILISTE(INELIS),' demandes.'
  print *
  print *,'num de date et valeurs aux pts (lon,lat) = (1,1), (1,5)'
  print *, 'et (',IDILON,',',IDILAT,')'

  do ILOOP = 1,ILISTE(INELIS)
    if (KCODCH(ILOOP).EQ.0 ) print *,ILOOP,'      ',PCHAMP(1,1,ILOOP),&
    &                   PCHAMP(1,5,ILOOP), PCHAMP(IDILON,IDILAT,ILOOP)
  enddo
ENDDO

! ------------------
!   TEST de WDHLIS
! ------------------
!
!  Pour faire varier la grille demandee, on fait l'appel
!  JNELIS fois, en changeant la grille a chaque fois...
!

DO INELIS=1,JNELIS

  CALL DIMGRILLE(CDGRIL(INELIS), IDILON, IDILAT)
  IF (ALLOCATED(PCHAMP)) DEALLOCATE(PCHAMP)
  ALLOCATE(PCHAMP(IDILON, IDILAT, JNELIS))

  KREPON=1
  KCODCH=-1
  CALL WDHLIS(KREPON, CDGRIL(INELIS), KOPZON(INELIS), KCORSG(:,INELIS),&
            & CDMODL, KTADAT, PECHEA, CDPARM, CDTNIV, KNIVAU, PCHAMP,  &
            & IDILON, IDILAT, JNELIS, KCODCH)

  print *
  print *,'-----------------------------------------------'
  print *,'!          TEST   DE   WDHLIS                 !'
  print *,'-----------------------------------------------'
  print *
  print *,'Code retour KREPON = ',KREPON
  print *
  print *,'Pour la requete num ',INELIS,' :'
  print *,' grille     : ',CDGRIL(INELIS)
  print *,' KOPZON     : ',KOPZON(INELIS)
  write (*,'(''KCORSG : '',6I5)') KCORSG(1:6,INELIS)
  print '(1X,A,20(6X,A11))',' modeles    : ',(CDMODL(ILOOP),ILOOP=1,JNELIS)
  print '(1X,A,20(I4,I3,I3,I5,2X))',' dates      : ',(KTADAT(1:4,ILOOP),ILOOP=1,JNELIS)
  print '(1X,A,20(F9.0,8X))',' echeances  : ',(PECHEA(ILOOP),ILOOP=1,JNELIS)
  print '(1X,A,20(7X,A10))',' parametres : ',(CDPARM(ILOOP),ILOOP=1,JNELIS)
  print '(1X,A,20(4X,A13))',' types niv  : ',(CDTNIV(ILOOP),ILOOP=1,JNELIS)
  print '(1X,A,20(I9,8X))',' niveaux    : ',(KNIVAU(ILOOP),ILOOP=1,JNELIS)
  print *
  print *,'WDHLIS a trouve ',KREPON,' champs sur les ',JNELIS,' demandes.'
  print *
  print *,'num de la liste et valeurs aux pts (lon,lat) = (1,1), (1,5)'
  print *, ' et (',IDILON,',',IDILAT,')'

  do ILOOP = 1,JNELIS
    if (KCODCH(ILOOP).EQ.0 ) print *,ILOOP,'      ',PCHAMP(1,1,ILOOP),&
    &                   PCHAMP(1,5,ILOOP), PCHAMP(IDILON,IDILAT,ILOOP)
  enddo
ENDDO

! print *,'JPIM = ',JPIM
! print *,'JPRB = ',JPRB
! print *,'JPRM = ',JPRM
stop
end

SUBROUTINE DIMGRILLE(CDGRIL, KDILON, KDILAT)
!
! Routine retournant les dimensions d'une grille
!

USE RGB_MODULE

IMPLICIT NONE

CHARACTER(LEN=JPMAXLGRINA) :: CDGRIL  ! symbolic name of the grid
INTEGER (KIND=JPIM) :: KDILON         ! Nb de longitudes ou nb de pts selon X
INTEGER (KIND=JPIM) :: KDILAT         ! Nb de latitudes ou nb de pts selon Y

INTEGER IRET, ILOOP, IGRIDNB
LOGICAL LLPRESENT

CALL RGB_INIT(IRET)
IF (IRET.LT.0) THEN
  WRITE(*,*) 'TESTER: PROBLEM WITH INITIALISATION PHASE !!!'
  WRITE(*,*) ''
  WRITE(*,*) '            -------------------------'
  WRITE(*,*) 'TESTER:  NO DATA IS RETURNED !!!'
  WRITE(*,*) '            -------------------------'
  STOP
ENDIF

LLPRESENT=.FALSE.
DO ILOOP = 1,NBGRID
  IF ( TRIM(CDGRIL).EQ.TRIM(CCNGRID(ILOOP)) ) THEN
    LLPRESENT=.TRUE.
    IGRIDNB=ILOOP
    EXIT
  ENDIF
ENDDO
IF (.NOT.LLPRESENT) THEN
  WRITE(*,*) 'TESTER: YOUR GRID ',TRIM(CDGRIL),' IS NOT REFERENCED'
  WRITE(*,*) ''
  WRITE(*,*) '            -------------------------'
  WRITE(*,*) 'TESTER:  NO DATA IS RETURNED !!!'
  WRITE(*,*) '            -------------------------'
  STOP
ENDIF


IF (NGRIDDES(IGRIDNB,1).EQ.90) THEN
  KDILON = NGRIDDES(IGRIDNB,2)  ! nb max de points selon X
  KDILAT = NGRIDDES(IGRIDNB,3)  ! nb max de points selon Y
ELSE
  KDILON = NGRIDDES(IGRIDNB,3)
  KDILAT = NGRIDDES(IGRIDNB,2)
ENDIF

RETURN
END

