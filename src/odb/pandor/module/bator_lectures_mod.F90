MODULE BATOR_LECTURES_MOD

USE PARKIND1,ONLY  : JPIM, JPRB, JPIB
USE YOMHOOK,ONLY   : LHOOK, DR_HOOK
USE YOMCOCTP, ONLY : NSATOB, NGTHRB, NSCATT, NSTB87, NSSMI, NSATEM
USE BUFR_MODULE
USE BATOR_MODULE
USE BATOR_INIT_MOD
USE BATOR_DECODBUFR_MOD
USE BATOR_DECODGRIB_MOD
USE BATOR_UTIL_MOD
USE BATOR_SAISIES_MOD

IMPLICIT NONE

!=============================================================
!  D. Puech   CNRM/GMAP/AAD    01/2000
!
!  Sous-programmes 
!     bator_lecobsoul, bator_lecobsoul0
!     bator_lecbufr, bator_lecbufr0
!     bator_lecgrib
!     bator_leclndiap   : lecture liste noire
!     bator_leclloc : lecture liste locale  LISTE_LOC
!     bator_leclnchaine
!=============================================================

CONTAINS

SUBROUTINE bator_lecobsoul(kfic,kobs,kw)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
! 
!  Sous-programmes utilises
!     bator_util : orders
!  Valeurs, Tableaux modifies
!     CLSID, INBOTP
!-------------------------------------------------------------
! Modification
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!-------------------------------------------------------------

  INTEGER(KIND=JPIM), INTENT(IN)    :: kfic              
  INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
  INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
  INTEGER(KIND=JPIM)                :: j,jobs ,jw ,ival , iw, ii, isup, ilw, ilnsup
  INTEGER(KIND=JPIB)                :: kw0
  INTEGER(KIND=JPIM)                :: iret, ierr, iretalloc
  INTEGER(KIND=JPIM),DIMENSION(6)   :: itdate
  REAL(KIND=JPRB), ALLOCATABLE      :: ztempo(:,:) 
  REAL(KIND=JPRB)                   :: ZHOOK_HANDLE
  CHARACTER(LEN=15)                 :: nomfic

! - 1 - initialisations
!--------------------------------------
  IF (LHOOK) CALL DR_HOOK('BATOR_LECOBSOUL',0,ZHOOK_HANDLE)
  IF (TREF_FICOBS(kfic)%nomfic /= '') THEN
    WRITE(nomfic,'(''OBSOUL.'',a8)') TREF_FICOBS(kfic)%nomfic
  ELSE
    nomfic = 'OBSOUL'
  ENDIF

! - 2 - initialisations
!--------------------------
  ALLOCATE (ztempo(JPNBWM,TREF_FICOBS(kfic)%ilwag),STAT=iretalloc)
  IF (iretalloc /= 0) THEN
    WRITE(batout,*) "** ERROR : bator_lecobsoul() cannot allocate memory for ztempo(:,:)"
    STOP 1
  ENDIF
  ilw    = TREF_FICOBS(kfic)%ilwag
  ilnsup = TREF_FICOBS(kfic)%ilsup
  kw0    = kw
  ierr   = 0

! - 3 - ouverture du fichier issu de l'extraction
!       lectures initiales
!-------------------------------------------------------------
  OPEN (NULOBI,FILE=nomfic,FORM='FORMATTED',STATUS='OLD',ERR=901)
 
  READ (NULOBI,*,ERR=902) ival,ival

! lecture   format obsoul historique sans bloc 200 
!--------------------------------------------------
  IF (ilnsup == 0)  THEN    
    WRITE(BATOUT,*) 'Lecture historique - sans bloc 200'
    DO jobs=1,TREF_FICOBS(kfic)%nbobs
      READ (NULOBI,*,ERR=902,END=100) &
          & ZENT(kobs+1,NCIRLN),ZENT(kobs+1,NCIOTP),ZENT(kobs+1,NCIOCH), &
          & ZENT(kobs+1,NCILAT),ZENT(kobs+1,NCILON),CLSID(kobs+1),       &
          & ZENT(kobs+1,NCIDAT),ZENT(kobs+1,NCIETM),ZENT(kobs+1,NCIALT), &
          & ZENT(kobs+1,NCINLV),ZENT(kobs+1,NCIRFL),ZENT(kobs+1,NCISTD), &
          & ((ztempo(jw,j),j=1,ilw),jw=1,INT(ZENT(kobs+1,NCINLV)))
      CALL bator_formdate(INT(ZENT(kobs+1,NCIDAT)),INT(ZENT(kobs+1,NCIETM)),itdate)
      IF (.NOT.(VerifDate(itdate))) THEN
        ierr = ierr+1
        CYCLE
      ENDIF
      DO jw=1,INT(ZENT(kobs+1,NCINLV))
        ZWAGON(kw+jw,1:ilw) = ztempo(jw,1:ilw)
      ENDDO
      kw = kw+INT(ZENT(kobs+1,NCINLV))
      IF (kw-kw0 > TREF_FICOBS(kfic)%nbwag) GO TO 903
      kobs = kobs+1
    ENDDO

! lecture   format obsoul historique avec bloc 200 
!----------------------------------------------------
  ELSE IF (ilnsup == -999) THEN
    WRITE(BATOUT,*) 'Lecture historique - avec bloc 200 en nombre variable'
    DO jobs=1,TREF_FICOBS(kfic)%nbobs
      READ (NULOBI,*,ERR=902,END=100) &
          & ZENT(kobs+1,NCIRLN),ZENT(kobs+1,NCIOTP),ZENT(kobs+1,NCIOCH), &
          & ZENT(kobs+1,NCILAT),ZENT(kobs+1,NCILON),CLSID(kobs+1),       &
          & ZENT(kobs+1,NCIDAT),ZENT(kobs+1,NCIETM),ZENT(kobs+1,NCIALT), &
          & ZENT(kobs+1,NCINLV),ZENT(kobs+1,NCIRFL),ZENT(kobs+1,NCISTD), &
          & ((ztempo(jw,j),j=1,ilw),jw=1,INT(ZENT(kobs+1,NCINLV)))
      ii = 0
      CALL bator_formdate(INT(ZENT(kobs+1,NCIDAT)),INT(ZENT(kobs+1,NCIETM)),itdate)
      IF (.NOT.(VerifDate(itdate))) THEN
        ierr = ierr+1
        CYCLE
      ENDIF
      DO jw=1,INT(ZENT(kobs+1,NCINLV))
        IF (ztempo(jw,1) == 200) THEN
          DO j=2,ilw
            ii = ii+1
            ZENTSUP(kobs+1,ii) = ztempo(jw,j)
          ENDDO
          ZENT(kobs+1,NCINLV)=ZENT(kobs+1,NCINLV)-1
        ELSE
          kw               = kw+1
          ZWAGON(kw,1:ilw) = ztempo(jw,1:ilw)
        ENDIF
      ENDDO
      IF (kw-kw0 > TREF_FICOBS(kfic)%nbwag ) GO TO 903
      kobs = kobs+1
    ENDDO

! lecture   format obsoul historique avec bloc 200 - fixe
!---------------------------------------------------------
  ELSE IF (ilnsup < 0) THEN
    WRITE(BATOUT,*) 'Lecture historique - avec bloc 200 en nombre fixe'
    DO jobs=1,TREF_FICOBS(kfic)%nbobs
      READ (NULOBI,*,ERR=902,END=100) &
          & ZENT(kobs+1,NCIRLN),ZENT(kobs+1,NCIOTP),ZENT(kobs+1,NCIOCH), &
          & ZENT(kobs+1,NCILAT),ZENT(kobs+1,NCILON),CLSID(kobs+1),       &
          & ZENT(kobs+1,NCIDAT),ZENT(kobs+1,NCIETM),ZENT(kobs+1,NCIALT), &
          & ZENT(kobs+1,NCINLV),ZENT(kobs+1,NCIRFL),ZENT(kobs+1,NCISTD), &
          & ((ztempo(jw,j),j=1,ilw),jw=1,INT(ZENT(kobs+1,NCINLV)))
      CALL bator_formdate(INT(ZENT(kobs+1,NCIDAT)),INT(ZENT(kobs+1,NCIETM)),itdate)
      IF (.NOT.(VerifDate(itdate))) THEN
        ierr = ierr+1
        CYCLE
      ENDIF
      DO j=1,IABS(ilnsup)
        iw                = ((j-1)/(ilw-1))+1
        ii                = ((ilw-1)*(1-iw))+1
        ZENTSUP(kobs+1,j) = ztempo(iw,j+ii)
      ENDDO
      isup                = ((IABS(ilnsup)-1)/(ilw-1)) + 1
      ZENT(kobs+1,NCINLV) = ZENT(kobs+1,NCINLV)-isup
      DO jw=1,INT(ZENT(kobs+1,NCINLV))
        ZWAGON(kw+jw,1:ilw) = ztempo(jw+isup,1:ilw)
      ENDDO
      kw = kw+INT(ZENT(kobs+1,NCINLV))
      IF (kw-kw0 > TREF_FICOBS(kfic)%nbwag) GO TO 903
      kobs = kobs+1
    ENDDO

! lecture    format obsoul 1 bloc 200 taille variable
!-------------------------------------------------------
  ELSE
    WRITE(BATOUT,*) 'Lecture historique - 1 bloc 200 de taille variable'
    DO jobs=1,TREF_FICOBS(kfic)%nbobs
      READ (NULOBI,*,ERR=902,END=100) &
          & ZENT(kobs+1,NCIRLN),ZENT(kobs+1,NCIOTP),ZENT(kobs+1,NCIOCH), &
          & ZENT(kobs+1,NCILAT),ZENT(kobs+1,NCILON),CLSID(kobs+1),       &
          & ZENT(kobs+1,NCIDAT),ZENT(kobs+1,NCIETM),ZENT(kobs+1,NCIALT), &
          & ZENT(kobs+1,NCINLV),ZENT(kobs+1,NCIRFL),ZENT(kobs+1,NCISTD), &
          & (ZENTSUP(kobs+1,j),j=1,ilnsup+1),                        &
          & ((ZWAGON(kw+jw,j),j=1,ilw),jw=1,INT(ZENT(kobs+1,NCINLV)))
      CALL bator_formdate(INT(ZENT(kobs+1,NCIDAT)),INT(ZENT(kobs+1,NCIETM)),itdate)
      IF (.NOT.(VerifDate(itdate))) THEN
        ierr = ierr+1
        CYCLE
      ENDIF
      kw = kw+int(ZENT(kobs+1,NCINLV))
      IF (kw-kw0 > TREF_FICOBS(kfic)%nbwag) GO TO 903
      kobs = kobs+1
    ENDDO
  ENDIF

  READ (NULOBI,*,END=200) ztempo(1,1)
  WRITE(BATOUT,*) 'WARNING : incoherence nbobs sur refdata : ', TREF_FICOBS(kfic)%format, &
                & '-',TREF_FICOBS(kfic)%nomfic
200 CONTINUE

! arret lecture sur fin de fichier
100 CONTINUE
  IF (TREF_FICOBS(kfic)%nbobs /= jobs-1) THEN
    write(BATOUT,*) 'WARNING : incoherence nbobs sur refdata : ', TREF_FICOBS(kfic)%format, &
                  & '-',TREF_FICOBS(kfic)%nomfic
    TREF_FICOBS(kfic)%nbobs = jobs-1
  ENDIF

  IF (ierr > 0) WRITE(BATOUT,'(a27,i8)') 'WARNING - date incorrecte :',ierr

  CLOSE(NULOBI)
  DEALLOCATE ( ztempo )

  IF (LHOOK) CALL DR_HOOK('BATOR_LECOBSOUL',1,ZHOOK_HANDLE)
  RETURN

!---------- Gestion des erreurs -------------------------------
901  CONTINUE
  WRITE(BATOUT,*) 'ERR : bator_lecobsoul : erreur ouverture ', nomfic
  STOP 1

902  CONTINUE
  WRITE(BATOUT,*) 'ERR : bator_lecobsoul : erreur lecture OBSOUL ',jobs
  STOP 1

903  CONTINUE
  WRITE(BATOUT,*) 'ERR : bator_lecobsoul : nb wagon > valeur refdata '
  CALL FLUSH(BATOUT)
  STOP 1

END SUBROUTINE bator_lecobsoul

!===============================================================================

SUBROUTINE bator_lecobsoul0(kfic)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!  Objet : lecture preliminaire  
!  arguments : klw = longueur d'un wagon = 5 si pas de refdata
!              klnsup = longueur entete complementaire 
!                    <0 -> ancien format (200 x x x x)*klnsup
!                          nouveau 200 x x x   (nb x = klnsup)
!-------------------------------------------------------------

  INTEGER(KIND=JPIM), INTENT(IN)    :: kfic
  INTEGER(KIND=JPIM)                :: ival, inbw, ilw, j, iotp, ioch, icodmes
  INTEGER(KIND=JPIM),DIMENSION(0:3) :: itb
  INTEGER(KIND=JPIM)                :: ilnsup, iretalloc
  CHARACTER(LEN=8)                  :: cval
  CHARACTER(LEN=15)                 :: nomfic
  REAL(KIND=JPRB)                   :: zval
  REAL(KIND=JPRB), ALLOCATABLE      :: ztval(:)
  REAL(KIND=JPRB)                   :: ZHOOK_HANDLE

! - 1 - ouverture du fichier issu de l'extraction
!       lecture initiale pour determiner le nb de donnees
!-------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('BATOR_LECOBSOUL0',0,ZHOOK_HANDLE)

  IF (TREF_FICOBS(kfic)%nomfic /= '') THEN
    WRITE(nomfic,'(''OBSOUL.'',a8)') TREF_FICOBS(kfic)%nomfic
  ELSE
    nomfic='OBSOUL'
  ENDIF
  IF (TREF_FICOBS(kfic)%nbobs > 0) THEN  ! lecture initiale pas indispensable

    WRITE(BATOUT,*) 'Pas de lecture initiale '

  ELSE  ! lecture initiale

    TREF_FICOBS(kfic)%nbobs=0
    TREF_FICOBS(kfic)%nbwag=0
    itb(:)=0
    ilw=TREF_FICOBS(kfic)%ilwag
    ALLOCATE (ztval(ilw),STAT=iretalloc)
    IF (iretalloc /= 0) THEN
      WRITE(batout,*) "** ERROR : bator_lecobsoul0() cannot allocate memory for ztval(:)"
      STOP 1
    ENDIF
    OPEN (NULOBI,FILE=nomfic,FORM='FORMATTED',STATUS='OLD',ERR=901)
    READ (NULOBI,*,ERR=902,END=200) ival,ival
100 continue
    READ (NULOBI,*,ERR=902,END=200) &
        & ival,iotp,ioch,zval,zval,cval,ival,ival,zval,inbw,ival,ival, &
        & (ztval(:),j=1,inbw)  
    TREF_FICOBS(kfic)%nbwag=TREF_FICOBS(kfic)%nbwag+inbw
    TREF_FICOBS(kfic)%nbobs=TREF_FICOBS(kfic)%nbobs+1
    icodmes = MOD(ioch,1000)
    IF (icodmes == NGTHRB) THEN
      inbw=inbw-3 ; itb(3)=1
    ELSEIF ((iotp == NSATOB).AND.(icodmes == NSTB87)) THEN
      inbw=inbw-1 ; itb(1)=1
    ELSEIF (iotp == NSCATT) THEN
      inbw=inbw-1 ; itb(1)=1
    ELSEIF (icodmes == NSSMI) THEN
      inbw=inbw-2 ; itb(2)=1
    ELSE
      itb(0)=1
    ENDIF
    GO TO 100
200 CONTINUE
    DEALLOCATE (ztval)
    IF (sum(itb(:)) > 1) THEN
      ilnsup = -999
    ELSE
      ilnsup = 0
      DO j=1,3
        ilnsup = MAX(ilnsup,itb(j)*j)
      ENDDO
      ilnsup = ilnsup*(5-1)*(-1)
    ENDIF
    TREF_FICOBS(kfic)%ilsup=ilnsup

  ENDIF
  WRITE(BATOUT,601) nomfic,TREF_FICOBS(kfic)%nbobs, &
                  & TREF_FICOBS(kfic)%nbwag

  CLOSE(NULOBI)

  IF (LHOOK) CALL DR_HOOK('BATOR_LECOBSOUL0',1,ZHOOK_HANDLE)
  RETURN

! ----- formats
601 format(/,'fichier ',a15,' : INBOBS = ',i8,' INBWAG = ',i8)

!---------- Gestion des erreurs -------------------------------
901  continue
  WRITE(BATOUT,*) 'ERR : bator_lecobsoul0 : erreur ouverture ', nomfic
  STOP 1

902  continue
  WRITE(BATOUT,*) 'ERR : bator_lecobsoul0 : erreur lecture OBSOUL ',TREF_FICOBS(kfic)%nbobs
  STOP 1

END SUBROUTINE bator_lecobsoul0

!===============================================================================

SUBROUTINE bator_lecbufr(kfic,kobs,kw)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/OBS    06/2004
!  Objet : appel du programme de decodage ad-hoc
!-------------------------------------------------------------

  INTEGER(KIND=JPIM), INTENT(IN)    :: kfic    
  INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
  INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
  CHARACTER(len=13)                 :: nomfic
  REAL(KIND=JPRB)                   :: ZHOOK_HANDLE
  CHARACTER(LEN=16)                 :: ctype
  INTEGER(KIND=jpim)                :: iret
!PLPL
  IF (LHOOK) CALL DR_HOOK('BATOR_LECBUFR',0,ZHOOK_HANDLE)

! decodage du buffer
!---------------------
  WRITE(nomfic,'(''BUFR.'',a8)') TREF_FICOBS(kfic)%nomfic
  ctype = TREF_FICOBS(kfic)%type
  SELECT CASE (ctype)
  CASE ('airs')
    call ExpandBufrFile(nomfic,ctype,airs,kobs,kw,kfic,iret)
  CASE ('aqua')
    IF (TRIM(nomfic)=='BUFR.airsbt') THEN
      call ExpandBufrFile(nomfic,ctype,airs_amsua,kobs,kw,kfic,iret)
    ELSE
      call ExpandBufrFile(nomfic,ctype,amsua,kobs,kw,kfic,iret)
    ENDIF
  CASE ('amsua')
    call ExpandBufrFile(nomfic,ctype,amsua,kobs,kw,kfic,iret)
  CASE ('amsub')
    call ExpandBufrFile(nomfic,ctype,amsub,kobs,kw,kfic,iret)
  CASE ('hirs')
    call ExpandBufrFile(nomfic,ctype,hirs,kobs,kw,kfic,iret)
  CASE ('ascat')
    call ExpandBufrFile(nomfic,ctype,ascat,kobs,kw,kfic,iret)
  CASE ('ersuwi')
    call ExpandBufrFile(nomfic,ctype,ersuwi,kobs,kw,kfic,iret)
  CASE ('geowind')
    call ExpandBufrFile(nomfic,ctype,geowind,kobs,kw,kfic,iret)
  CASE ('sev')
    call ExpandBufrFile(nomfic,ctype,sev,kobs,kw,kfic,iret)
  CASE ('qscat')
    call ExpandBufrFile(nomfic,ctype,qscat,kobs,kw,kfic,iret)
  CASE ('gpsro')
    call ExpandBufrFile(nomfic,ctype,gpsro,kobs,kw,kfic,iret)
  CASE ('ssmi')
    call ExpandBufrFile(nomfic,ctype,ssmi,kobs,kw,kfic,iret)
  CASE ('ssmis')
    call ExpandBufrFile(nomfic,ctype,ssmis,kobs,kw,kfic,iret)
  CASE ('radarv')
!   call ExpandBufrFile(nomfic,ctype,radarv,kobs,kw,kfic,iret)
    call bator_lbufr_radar(nomfic,kobs,kw,kfic)
  CASE ('iasi','iasi2')
    call ExpandBufrFile(nomfic,ctype,iasi,kobs,kw,kfic,iret)
  CASE DEFAULT
    WRITE(BATOUT,701) ctype
    STOP 1
  END SELECT

  IF (LHOOK) CALL DR_HOOK('BATOR_LECBUFR',1,ZHOOK_HANDLE)
  RETURN

! formats
!---------------------------------
701 format(/,'ERR : type bufr inconnu ds lecbufr  cf refdata : ',a8,/)

END SUBROUTINE bator_lecbufr

!===============================================================================

SUBROUTINE bator_lecbufr0(kfic)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/OBS    02/2005
!  Objet : lecture preliminaire 
!-------------------------------------------------------------

  INTEGER(KIND=JPIM), INTENT(IN) :: kfic
  INTEGER(KIND=JPIM)             :: iret, iword, inbloc, nulbufr
  REAL(KIND=JPRB)                :: ZHOOK_HANDLE
  CHARACTER(LEN=13)              :: nomfic  

  IF (LHOOK) CALL DR_HOOK('BATOR_LECBUFR0',0,ZHOOK_HANDLE)
 
! lecture du bufr
!----------------------------------
  inbloc = 0
  iret   = 0
  WRITE(nomfic,'(''BUFR.'',a8)') TREF_FICOBS(kfic)%nomfic
  CALL pbopen(nulbufr,TRIM(nomfic),'r',iret)
  IF (iret /= 0) THEN
    WRITE(BATOUT,801)
    STOP 1
  ENDIF
  iret = 0
100 continue
  CALL pbbufr(nulbufr,kbuff,jbyte,kbufl,iret)
  IF(iret == -1) GO TO 200
  IF(iret < -1) THEN
    WRITE(BATOUT,802)
    STOP 1
  ENDIF
  iret  = 0
  iword = kbufl/(jbpw/8)+1
  CALL bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  IF (iret /= 0) THEN
    WRITE(BATOUT,803)
    STOP 1
  ENDIF
  iret   = 0
  inbloc = inbloc+ksup(6)
  GO TO 100
200 continue
  CALL pbclose(nulbufr,iret)

  IF(TREF_FICOBS(kfic)%nbwag < 0) THEN
    WRITE(BATOUT,701) TREF_FICOBS(kfic)%type
    STOP 1
  ENDIF
  TREF_FICOBS(kfic)%nbsubset = 1
  IF (TREF_FICOBS(kfic)%type == 'radarv') THEN
    IF (ksup(6) > 1) inbloc = inbloc/512 ! cas des BUFR avec 512 subsets
    TREF_FICOBS(kfic)%nbsubset = inbloc
    inbloc                     = 1
  ENDIF
  inbloc                  = inbloc*TREF_FICOBS(kfic)%coobs
  TREF_FICOBS(kfic)%nbobs = inbloc
  TREF_FICOBS(kfic)%nbwag = inbloc*TREF_FICOBS(kfic)%nbwag*TREF_FICOBS(kfic)%nbsubset
  WRITE(BATOUT,601) nomfic,inbloc,TREF_FICOBS(kfic)%nbwag

  IF (LHOOK) CALL DR_HOOK('BATOR_LECBUFR0',1,ZHOOK_HANDLE)
  RETURN

! formats
!---------------------------------
601 format(/,'fichier ',a15,' : INBOBS = ',i8,' INBWAG = ',i8)
701 format(/,'ERR : type bufr inconnu   cf refdata : ',a8,/)
702 format(/,'ERR : nb de wagon trop grand ',/)
801 format(/,'ERR : lecbufr0  Pb ouverture ',/)
802 format(/,'ERR : lecbufr0  Pb lecture pbbufr ',/)
803 format(/,'ERR : lecbufr0  Pb lecture bus012 ',/)

END SUBROUTINE bator_lecbufr0

!===============================================================================

SUBROUTINE bator_lecgrib(kfic,kobs,kw)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/OBS    07/2004
!          appel du programme de decodage ad-hoc
!-------------------------------------------------------------

  INTEGER(KIND=JPIM), INTENT(IN)    :: kfic
  INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
  INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
  REAL(KIND=JPRB)                   :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('BATOR_LECGRIB',0,ZHOOK_HANDLE)
 
! decodage du buffer
!---------------------
  SELECT CASE (TREF_FICOBS(kfic)%type)
    CASE ('sev')
      CALL bator_lgrib_sev(kobs,kw)
    CASE ('sevb')
      CALL bator_lgrib_sevb(kobs,kw)
    CASE DEFAULT
      WRITE(BATOUT,701) TREF_FICOBS(kfic)%type
      STOP 1
  END SELECT

  IF (LHOOK) CALL DR_HOOK('BATOR_LECGRIB',1,ZHOOK_HANDLE)
  RETURN

! formats
!---------------------------------
701 format(/,'ERR : type bufr inconnu   cf refdata : ',a8,/)

END SUBROUTINE bator_lecgrib

!===============================================================================

SUBROUTINE bator_lecgrib0(kfic)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/OBS    01/2006
!  Objet : lecture preliminaire 
!-------------------------------------------------------------

  INTEGER(KIND=JPIM), INTENT(IN) :: kfic
  INTEGER(KIND=JPIM)             :: iret, i1, nb1, i2, nb2, inbsaut, inbloc
  CHARACTER(LEN=12)              :: cgrid
  REAL(KIND=JPRB)                :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('BATOR_LECGRIB0',0,ZHOOK_HANDLE)

  inbsaut = 1

  IF (TREF_FICOBS(kfic)%nbwag < 0) THEN
    WRITE(BATOUT,701) TREF_FICOBS(kfic)%type
    STOP 1
  ENDIF
  SELECT CASE (TREF_FICOBS(kfic)%type)
    CASE ('sev')
      cgrid   = 'SPACEMS08'
      i1      = 2
      i2      = 3
      inbsaut = NFREQ_SEV
      CALL rgb_init(iret)
      IF (iret < 0) THEN
        WRITE(BATOUT,801) iret
        STOP 1
      ENDIF
      CALL rgb_getparam(cgrid,i1,nb1,iret)
      nb1 = INT(nb1/inbsaut)
      IF (iret < 0) THEN
        WRITE(BATOUT,802) iret,i1
        STOP 1
      ENDIF
      CALL rgb_getparam(cgrid,i2,nb2,iret)
      nb2 = INT(nb2/inbsaut)
      IF (iret < 0) THEN
        WRITE(BATOUT,803) iret,i2
        STOP 1
      ENDIF
    CASE ('sevb')
      cgrid = 'GRIBEX read'
      nb1   = NLON_GRIB/NFREQ_SEV
      nb2   =NLAT_GRIB/NFREQ_SEV
  END SELECT
 
  inbloc                  = nb1*nb2*TREF_FICOBS(kfic)%coobs
  TREF_FICOBS(kfic)%nbobs = inbloc
  TREF_FICOBS(kfic)%nbwag = inbloc*TREF_FICOBS(kfic)%nbwag
  WRITE(BATOUT,601) cgrid,inbloc,TREF_FICOBS(kfic)%nbwag

IF (LHOOK) CALL DR_HOOK('BATOR_LECGRIB0',1,ZHOOK_HANDLE)
RETURN

!  formats
!---------------------------------
601 format(/,'fichier grib ',a15,' : INBOBS = ',i8,' INBWAG = ',i8)
701 format(/,'ERR : type grib inconnu   cf refdata : ',a8,/)
801 format(/,'ERR : lecgrib0/rgb_init  iret = ',i3,/)
802 format(/,'ERR : lecgrib0/rgb_getparam',i2,'  iret = ',i3,/)
803 format(/,'ERR : lecgrib0/rgb_getparam',i2,'  iret = ',i3,/)

END SUBROUTINE bator_lecgrib0

!===============================================================================

SUBROUTINE bator_leclndiap

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000

!  Sous-programmes utilises
!  Valeurs, Tableaux modifies
!-------------------------------------------------------------
! format de LISTE_NOIRE_DIAP
!   champ 1 : type d'observation                   : LN_DIAP(x)%iotp
!   champ 2 : code message format lettre simplifie : pas lu
!   champ 3 : code message                         : LN_DIAP(x)%icodmes
!   champ 4 : numero de variable "NVNUMB"          : LN_DIAP(x)%ivarno
!   champ 5 : indicatif                            : LN_DIAP(x)%cident
!   champ 6 : date - non utilise                   : pas lu
! facultatif
!   champ 7 : code indicatif de ce qui suit
!     PROF2 definition de 3 couches avec 2 niveaux de pression
!   suite des infos
!     PROF2 -> xxxx xxxx x x x xxxx=pression x=1 (action) Hxx
!        Hxx xx= heure reseau  facultatif
!-------------------------------------------------------------
! Modifications 
!    09/02/2000 : D. Puech : changement liste noire 
!        ajout de la valeur du code message dans LISTE_NOIRE_DIAP
!-------------------------------------------------------------

  INTEGER(KIND=JPIM) :: ivg, j, il
  CHARACTER(LEN=180) :: chaine
  REAL(KIND=JPRB)    :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('BATOR_LECLNDIAP',0,ZHOOK_HANDLE)
  NBLNDIAP(:)        = 0
  LN_DIAP(:)%iaction = 0 ! blacklistage
  LN_DIAP(:)%code    = ''
  LN_DIAP(:)%cident  = ''
  DO j=1,20
    LN_DIAP(:)%vref(j) = -1
  ENDDO
  il = 0

! - 1 - ouverture/lecture du fichier LISTE_NOIRE_DIAP
!-------------------------------------------------------------
  OPEN (NULFLN,FILE='LISTE_NOIRE_DIAP',FORM='FORMATTED',STATUS='OLD',IOSTAT=ivg)
 
  IF (ivg /= 0) THEN
    WRITE (BATOUT,801) ivg
  ELSE
    DO
      il=il+1
    2     continue
      READ (NULFLN,FMT=100,ERR=2,END=1)    &
          & LN_DIAP(il)%iotp,                 &! type d'observation (NCMOTP)
          & LN_DIAP(il)%icodmes,              &! code message (NCMOCH)
          & LN_DIAP(il)%ivarno,               &! numero de variable (NCMVNM)
          & LN_DIAP(il)%cident,               &! indicatif 
          & chaine  
      NBLNDIAP(LN_DIAP(il)%iotp) = NBLNDIAP(LN_DIAP(il)%iotp) + 1
      IF ((chaine(1:1) /= '').AND.(chaine(1:1) /= '!')) &
         & CALL bator_leclnchaine(chaine,il,0)  
    ENDDO
  ENDIF
1 continue
  CLOSE (NULFLN)

  IF (LHOOK) CALL DR_HOOK('BATOR_LECLNDIAP',1,ZHOOK_HANDLE)
  RETURN

!---------- Formats -------------------------------------------
100 format(i2,1x,10x,1x,i3,1x,i3,1x,a8,1x,8x,1x,180a)
801 format(/,' Warning : Ouverture LISTE_NOIRE_DIAP impossible :  ' &
 & 'Code : ',I13,/)  

!---------- Gestion des erreurs -------------------------------

END SUBROUTINE bator_leclndiap

!===============================================================================

SUBROUTINE bator_leclloc

!--------------------------------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    11/2001

!    lecture du fichier  LISTE_LOCALE  
!      format du fichier  action = a1, obstype = i3, codetype = i4, ident = a9 
!      + facultatif    code producteur i4 (cycle 26)
!       varno = i4, code/nbcode = a4i1 , nbcode*valeur = nbcode*i8
!      action =   N=black-liste (=0 defaut)   O=forcage (=1)   E=elimination (=-1)
!      code=PPPP -> niveaux tranche de pression, numero canal pour sat

!--------------------------------------------------------------------------------------
! Modifications  
!--------------------------------------------------------------------------------------

  CHARACTER(LEN=180) :: chaine
  CHARACTER(LEN=1)   :: cc
  CHARACTER(LEN=3)   :: cvarno
  CHARACTER(LEN=250) :: chain0
  INTEGER(KIND=JPIM) :: il,ivg,j
  REAL(KIND=JPRB)    :: ZHOOK_HANDLE
 
  IF (LHOOK) CALL DR_HOOK('BATOR_LECLLOC',0,ZHOOK_HANDLE)
  LELIM            = .FALSE.
  LN_LOC(:)%code   = ''
  LN_LOC(:)%cident = ''
  LN_LOC(:)%ivarno = -999
  DO j=1,20
    LN_LOC(:)%vref(j) = 0
  ENDDO
  il = 0
  OPEN (NULFLN,FILE='LISTE_LOC',FORM='FORMATTED',STATUS='OLD',IOSTAT=ivg)

  IF  (ivg /= 0) THEN
    WRITE (BATOUT,801) 
  ELSE
    ligne : DO  ! lecture du fichier
      READ (NULFLN,'(250a)',IOSTAT=ivg,END=1) chain0
      IF ( ivg > 0 ) THEN
        WRITE (BATOUT,802) ivg
        STOP 2
      ENDIF
      IF ((chain0(1:1)=="!").OR.(chain0(1:1)=="x")) CYCLE
      il = il+1
! lecture des donnees obligatoires
!------------------------------------
      READ (chain0,'(a1,i3,i4,a9,i4,1x,a3,1x,180a)',IOSTAT=ivg,END=1) cc,           &
           & LN_LOC(il)%iotp,LN_LOC(il)%icodmes,LN_LOC(il)%cident,LN_LOC(il)%iprod, &
           & cvarno, chaine  
      IF (cvarno /= '   ') READ(cvarno,'(i3)') LN_LOC(il)%ivarno
      IF (ivg > 0) THEN
        WRITE (BATOUT,802) ivg
        STOP 2
      ENDIF
! lecture des donnees facultatives
!----------------------------------------------
      SELECT CASE (cc)
        CASE ('N')
          LN_LOC(il)%iaction = 0
           NBLNLOC(2)        = NBLNLOC(2)+1   ! blacklist
        CASE ('E')  
          LN_LOC(il)%iaction = -1
          NBLNLOC(1)         = NBLNLOC(1)+1  ! elimination
          LELIM              = .true.
        CASE ('O')
          LN_LOC(il)%iaction = 1
          NBLNLOC(3)         = NBLNLOC(3)+1   ! forcage
      END SELECT
      IF ((chaine(1:1) /= '').AND.(chaine(1:1) /= '!')) &
         & CALL bator_leclnchaine(chaine,il,1)  
    ENDDO ligne
  ENDIF
1 continue
  CLOSE(NULFLN)
  NBLOCMAX = il

  IF (LHOOK) CALL DR_HOOK('BATOR_LECLLOC',1,ZHOOK_HANDLE)
  RETURN

!---------- Formats -------------------------------------------
801 format(/,' Warning : pas de fichier LISTE_LOC ',/)
802 format(/,' ERR : pb de format sur LISTE_LOC ',i10,/)

END SUBROUTINE bator_leclloc

!===============================================================================

SUBROUTINE bator_leclnchaine(chaine,kl,ktype)

!--------------------------------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    06/2002
! 
!    decodage chaine  liste noire
! 
!--------------------------------------------------------------------------------------
! Modifications  
!--------------------------------------------------------------------------------------

  CHARACTER(LEN=180)        :: chaine
  INTEGER(KIND=JPIM)        :: kl,ktype
  INTEGER(KIND=JPIM)        :: i0,in,ireso,iheure, inbcode
  TYPE(TAB_LN),DIMENSION(1) :: YL_TAB_LOC
  REAL(KIND=JPRB)           :: ZHOOK_HANDLE
 
  IF (LHOOK) CALL DR_HOOK('BATOR_LECLNCHAINE',0,ZHOOK_HANDLE)
  IF (ktype == 0) THEN
    YL_TAB_LOC(1) = LN_DIAP(kl)
  ELSE
    YL_TAB_LOC(1) = LN_LOC(kl)
  ENDIF
  i0 = 1
  IF (chaine(1:1) /= 'H') THEN
    YL_TAB_LOC(1)%code = chaine(1:4)
    READ(chaine(5:5),'(i1)') inbcode
    IF (YL_TAB_LOC(1)%code /= 'PROF') THEN
      DO in=1,inbcode
        i0 = 6+(in-1)*8
        READ(chaine(i0:i0+8),*) YL_TAB_LOC(1)%vref(in)
      ENDDO
      i0 = 6+inbcode*8 + 2
    ELSE
      YL_TAB_LOC(1)%vref(1) = inbcode
      DO in=1,inbcode
        i0 = 6+(in-1)*8
        READ(chaine(i0:i0+8),*) YL_TAB_LOC(1)%vref(in+1)
      ENDDO
      DO in=1,inbcode+1
        i0 = 6+(inbcode)*8+(in-1)*2
        READ(chaine(i0:i0+1),*) YL_TAB_LOC(1)%vref(in+inbcode+1)
      ENDDO
      i0 = 6+inbcode*8+(inbcode+1)*2 + 2
    ENDIF
    IF (ktype == 0) THEN
      LN_DIAP(kl) = YL_TAB_LOC(1)
    ELSE
      LN_LOC(kl) = YL_TAB_LOC(1)
    ENDIF
  ENDIF

  IF ((chaine(i0:i0) == ' ').OR.(chaine(i0:i0) == '!')) THEN
     IF (LHOOK) CALL DR_HOOK('BATOR_LECLNCHAINE',1,ZHOOK_HANDLE)
     RETURN
  ENDIF

  IF (chaine(i0:i0) /= 'H') THEN
    WRITE(BATOUT,*) 'Attention : revoir ecriture LISTE_LOC'
    IF (LHOOK) CALL DR_HOOK('BATOR_LECLNCHAINE',1,ZHOOK_HANDLE)
    RETURN
  ENDIF
  ireso = 1
  DO WHILE (chaine(i0:i0) == 'H')
    READ(chaine(i0+1:i0+2),*) iheure
    IF (iheure == NRESO) ireso = 0
    i0 = i0+4
  ENDDO
  IF (kl > 1) kl = kl-ireso

  IF (LHOOK) CALL DR_HOOK('BATOR_LECLNCHAINE',1,ZHOOK_HANDLE)
  RETURN
END SUBROUTINE bator_leclnchaine

!===============================================================================

SUBROUTINE bator_lecrefdata(knbfic)

!--------------------------------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    06/2002
! 
!    decodage fichier refdata
!    initialisation TREF_FICOBS 
!    initialisations complementaires 
!--------------------------------------------------------------------------------------
! Modifications  
!--------------------------------------------------------------------------------------

  INTEGER(KIND=JPIM), INTENT(OUT)  :: knbfic
  INTEGER(KIND=JPIM)               :: j, iret, inbgrib
  CHARACTER(len=256)               :: cl_env
  CHARACTER(len=200),DIMENSION(50) :: chaine
  REAL(KIND=JPRB)                  :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('BATOR_LECREFDATA',0,ZHOOK_HANDLE)
  TREF_FICOBS(:)%nomfic = ""
  TREF_FICOBS(:)%type   = ""
  chaine(:)             = ""
  knbfic                = 1
  j                     = 1
  inbgrib               = 0 

  OPEN(NULOBI,FILE='refdata',FORM='FORMATTED',STATUS='OLD',IOSTAT=iret)
  READ(NULOBI,'(a8,1x,a8,1x,a16,1x,i8,1x,i2,1x,a200)',IOSTAT=iret) &
      & TREF_FICOBS(j)%nomfic,TREF_FICOBS(j)%format,TREF_FICOBS(j)%type, &
      & TREF_FICOBS(j)%date,TREF_FICOBS(j)%heure,chaine(j)
  IF (TREF_FICOBS(j)%type(1:3) == "200") THEN   ! test ancien format  
    REWIND(NULOBI)
    READ(NULOBI,'(a8,1x,a8,1x,i8,1x,i2,1x,a200)',IOSTAT=iret) &
       & TREF_FICOBS(j)%type,TREF_FICOBS(j)%format,TREF_FICOBS(j)%date, &
       & TREF_FICOBS(j)%heure,chaine(j)
    TREF_FICOBS(j)%nomfic = TREF_FICOBS(j)%type
  ENDIF
  IF (iret /= 0) THEN   ! seul cas possible = obsoul -> init implicite
    TREF_FICOBS(j)%format = 'OBSOUL' 
    CALL getenv('ODB_ANALYSIS_DATE', cl_env)
    READ(cl_env(1:8),'(i8)') NDATE
    CALL getenv('ODB_ANALYSIS_TIME', cl_env)
    READ(cl_env(1:8),'(i8)') NRESO
    NRESO = NRESO/10000
    knbfic = 1
  ELSE  ! possibilite plusieurs fichiers 
    DO WHILE (iret == 0 .AND. j < SIZE(tref_ficobs))
      j = j+1
      READ(NULOBI,'(a8,1x,a8,1x,a16,1x,i8,1x,i2,1x,a200)',IOSTAT=iret) &
         & TREF_FICOBS(j)%nomfic,TREF_FICOBS(j)%format,TREF_FICOBS(j)%type, &
         & TREF_FICOBS(j)%date,TREF_FICOBS(j)%heure,chaine(j)
      IF (iret == 0) THEN
        IF ((TREF_FICOBS(j)%date /= TREF_FICOBS(1)%date).OR. &
        &   (TREF_FICOBS(j)%heure /= TREF_FICOBS(1)%heure)) THEN
          WRITE(BATOUT,801) j,TREF_FICOBS(j)%date,TREF_FICOBS(j)%heure
          j = j-1
        ENDIF
      ENDIF
    ENDDO
    knbfic = j-1
    NDATE = TREF_FICOBS(1)%date
    NRESO = TREF_FICOBS(1)%heure   
  ENDIF
  CLOSE(NULOBI)
  DO j=1,knbfic
    IF (chaine(j) /= '') THEN ! nbwag = nb total de wagon 
      READ (chaine(j),*) TREF_FICOBS(j)%nbobs,TREF_FICOBS(j)%nbwag, &
          & TREF_FICOBS(j)%ilwag,TREF_FICOBS(j)%ilsup
    ELSE
      TREF_FICOBS(j)%nbobs = -999  ! nbwag = nb wagon/obs pour bufr ou grib  
      CALL bator_initlong(TREF_FICOBS(j)%format,TREF_FICOBS(j)%type, &
                        & TREF_FICOBS(j)%coobs,TREF_FICOBS(j)%nbwag, &    ! "dim1" des tableaux Z*
                        & TREF_FICOBS(j)%ilwag,TREF_FICOBS(j)%ilsup)  ! dim2 des tableaux 
    ENDIF
    IF (TREF_FICOBS(j)%format == 'GRIB') inbgrib = inbgrib+1
  ENDDO
  IF (inbgrib > 1) THEN
    WRITE(BATOUT,802)
    STOP 1
  ENDIF

  IF (LHOOK) CALL DR_HOOK('BATOR_LECREFDATA',1,ZHOOK_HANDLE)
  RETURN

! formats
!------------
801 format('ERR : lecrefdata  incoherence de date  ligne ',i2,3x,i8,'-',i2)
802 format(/,'ERR : lecrefdata  un seul fichier grib par sous-base ',/)

END SUBROUTINE bator_lecrefdata

!=============================================================
!  D. Puech   CNRM/GMAP/AAD    11/2005
! 
!  elim  LAMFLAG et ZENT(jobs,15)==1  (idem zone)
!        ou lecture LISTE_LOC (E)        
!=============================================================

SUBROUTINE bator_elim

#include "bator_fonction.h"

  INTEGER(KIND=JPIM)                     :: jobs, iotp, icodmes, iprod, inlv, inbniv
  INTEGER(KIND=JPIM),DIMENSION(NBLOCMAX) :: itlnloc
  INTEGER(KIND=JPIM)                     :: ilnlocw, ivref, iovnm, ioecr
  INTEGER(KIND=JPIB)                     :: iwecr, iw0, jw
  REAL(KIND=JPRB)                        :: vppp
  REAL(KIND=JPRB)                        :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('BATOR_ELIM',0,ZHOOK_HANDLE)

! - 1 - Traitement 
!---------------------------------------------------------

  WRITE(BATOUT,101)

  iw0   = 0
  iwecr = 0
  ioecr = 0

boucle_obs : DO jobs=1,INBOBS
    iotp = INT(ZENT(jobs,NCIOTP))
    icodmes = MOD( INT(ZENT(jobs,NCIOCH)) , 1000 )
    iprod = MOD( INT(ZENT(jobs,NCIOCH))/1000 , 1000 )
    inlv  = INT(ZENT(jobs,NCINLV))  
    CALL bator_saisielnloc(-1,iotp,icodmes,CLSID(jobs),iprod,itlnloc)

    IF (iotp == NSATEM) THEN
      ivref = INT(ZENTSUP(jobs,1))
      IF (CLSID(jobs)(6:8) == '784') ivref = 11
    ENDIF

    IF ((.NOT.LAMFLAG).OR.(INT(ZENT(jobs,15)) == 1)) THEN   ! zone ok
      inbniv = inlv
      boucle_wagon : DO jw=1,inlv
        ilnlocw = -999  
        iovnm = INT(ZWAGON(iw0+jw,NCIVNM))
        IF (iotp /= NSATEM) THEN
          ivref = iovnm
        ENDIF
        vppp = ABS( ZWAGON(iw0+jw,NCIPPP) )
        IF ((iovnm /= 119).AND.(iovnm /= 192)) vppp = vppp/100.
        IF (SUM(IABS(itlnloc(:))) /= 0) CALL bator_saisielnlocw(itlnloc,ivref,jobs,vppp,ilnlocw)
        IF (ilnlocw == -1) THEN   ! elimination
          inbniv = inbniv-1 
        ELSE ! ecriture
          iwecr = iwecr+1
          ZWAGON(iwecr,:) = ZWAGON(iw0+jw,:)
        ENDIF
      ENDDO boucle_wagon
      IF (inbniv > 0) THEN ! ecriture obs 
        ioecr              = ioecr+1
        ZENT(ioecr,:)      = ZENT(jobs,:)
        ZENT(ioecr,NCINLV) = inbniv
        IF (lexsup) ZENTSUP(ioecr,:) = ZENTSUP(jobs,:)
        CLSID(ioecr) = CLSID(jobs)
      ENDIF
    ENDIF
    iw0 = iw0+inlv
      
  ENDDO boucle_obs

  IF (ioecr > 0) THEN
    INBOBS           = ioecr
    INBWTOT          = iwecr
    ZENT(ioecr+1:,:) = RABSO
    IF (lexsup) ZENTSUP(ioecr+1:,:) = RABSO
    ZWAGON(iwecr+1:,:) = RABSO
    CLSID(ioecr+1:) = ''
  ELSE
    WRITE(BATOUT,102) 
    INBOBS  = 0
    INBWTOT = 0
  ENDIF

! - 2 - formats 
!---------------------------------------------------------
101     format(/,'Elimination de donnees ')
102     format('ERR : aucune donnee selectionnee')

IF (LHOOK) CALL DR_HOOK('BATOR_ELIM',1,ZHOOK_HANDLE)
END SUBROUTINE bator_elim

END MODULE BATOR_LECTURES_MOD
!=============================================================
