MODULE BATOR_LECTURES_MOD

USE PARKIND1,ONLY  : JPIM, JPRD, JPIB
USE YOMHOOK,ONLY   : LHOOK, DR_HOOK
USE YOMCOCTP, ONLY : NSATOB, NGTHRB, NSCATT, NSTB87, NSSMI, NSATEM
USE BUFR_MOD
USE BATOR_MODULE
USE BATOR_INIT_MOD
<<<<<<< HEAD
USE BATOR_DECODGRIB_MOD
=======
>>>>>>> mf-CY46T1_bf.02
USE BATOR_SAISIES_MOD
USE NETCDF
USE BATOR_DATETIME_MOD

!USE HDF5
USE BATOR_DECODHDF5_BALT

IMPLICIT NONE

!=============================================================
!  D. Puech   CNRM/GMAP/AAD    01/2000
!  F. Guillaume                07/2015
!  Sous-programmes 
!     bator_lecobsoul, bator_lecobsoul0
!     bator_lecbufr0
!     bator_leclndiap   : lecture liste noire
!     bator_leclloc : lecture liste locale  LISTE_LOC
!     bator_leclnchaine
!     ReadBatormap : lecture du fichier batormap
!     ReadBufrConfig : lecture de param.cfg for BUFR files
!     ReadGpssolWhiteList : lecture de liste blanche GPSSOL
!     ReadNetcdfConfig : lecture de param.cfg for NETCDF files
!     ReadHdf5Config : lecture de param.cfg for HDF5 files
!=============================================================

CONTAINS

SUBROUTINE bator_lecobsoul(kfic,nomfic,kobs,kw,TabSlots)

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
!        F. Guillaume  18/06/2010 call Abor1 instead using STOP
!-------------------------------------------------------------

  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=JPIM), INTENT(IN)    :: kfic              
  INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
  INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
  INTEGER(KIND=JPIM)                :: j,jobs ,jw ,ival , iw, ii, isup, ilw, ilnsup
  INTEGER(KIND=JPIB)                :: kw0
  INTEGER(KIND=JPIM)                :: iret, ierr, iretalloc
  INTEGER(KIND=JPIM),DIMENSION(6)   :: itdate
  REAL(KIND=JPRD), ALLOCATABLE      :: ztempo(:,:) 
  REAL(KIND=JPRD)                   :: ZHOOK_HANDLE
  CHARACTER(LEN=*),intent(in)                 :: nomfic
  CHARACTER(LEN=256)                :: cl_error
!FGFG
  REAL(KIND=JPRD)                   :: rtrash

! - 1 - initialisations
!--------------------------------------
  IF (LHOOK) CALL DR_HOOK('BATOR_LECOBSOUL',0,ZHOOK_HANDLE)
!  IF (TREF_FICOBS(kfic)%nomfic /= '') THEN
!    WRITE(nomfic,'(''OBSOUL.'',a8)') TREF_FICOBS(kfic)%nomfic
!  ELSE
!    nomfic = 'OBSOUL'
!  ENDIF

! - 2 - initialisations
!--------------------------
  ALLOCATE (ztempo(JPNBWM,TREF_FICOBS(kfic)%ilwag),STAT=iretalloc)
  IF (iretalloc /= 0) CALL Abor1('** ERROR : bator_lecobsoul() cannot allocate memory for ztempo(:,:)')
  ilw    = TREF_FICOBS(kfic)%ilwag
  ilnsup = TREF_FICOBS(kfic)%ilsup
  kw0    = kw
  ierr   = 0

! - 3 - ouverture du fichier issu de l'extraction
!       lectures initiales
!-------------------------------------------------------------
  OPEN (NULOBI,FILE=trim(nomfic),FORM='FORMATTED',STATUS='OLD',ERR=901)
 
  READ (NULOBI,*,ERR=902) ival,ival

! lecture   format obsoul historique sans bloc 200 
!--------------------------------------------------
  IF (ilnsup == 0)  THEN    
    WRITE(BATOUT,*) 'Lecture historique - sans bloc 200'
    DO jobs=1,TREF_FICOBS(kfic)%nbobs
      READ (NULOBI,*,ERR=902,END=100) &
!         & ZENT(kobs+1,NCIRLN),ZENT(kobs+1,NCIOTP),ZENT(kobs+1,NCIOCH), &
          & rtrash,ZENT(kobs+1,NCIOTP),ZENT(kobs+1,NCIOCH), &
          & ZENT(kobs+1,NCILAT),ZENT(kobs+1,NCILON),CLSID(kobs+1),       &
          & ZENT(kobs+1,NCIDAT),ZENT(kobs+1,NCIETM),ZENT(kobs+1,NCIALT), &
          & ZENT(kobs+1,NCINLV),ZENT(kobs+1,NCIRFL),ZENT(kobs+1,NCISTD), &
          & ((ztempo(jw,j),j=1,ilw),jw=1,INT(ZENT(kobs+1,NCINLV)))
      IF (.NOT.(VerifDate(ReturnDateArray(NewDate(INT(ZENT(kobs+1,NCIDAT)),INT(ZENT(kobs+1,NCIETM)))),TabSlots))) THEN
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
!         & ZENT(kobs+1,NCIRLN),ZENT(kobs+1,NCIOTP),ZENT(kobs+1,NCIOCH), &
          & rtrash,ZENT(kobs+1,NCIOTP),ZENT(kobs+1,NCIOCH), &
          & ZENT(kobs+1,NCILAT),ZENT(kobs+1,NCILON),CLSID(kobs+1),       &
          & ZENT(kobs+1,NCIDAT),ZENT(kobs+1,NCIETM),ZENT(kobs+1,NCIALT), &
          & ZENT(kobs+1,NCINLV),ZENT(kobs+1,NCIRFL),ZENT(kobs+1,NCISTD), &
          & ((ztempo(jw,j),j=1,ilw),jw=1,INT(ZENT(kobs+1,NCINLV)))
      ii = 0
      IF (.NOT.(VerifDate(ReturnDateArray(NewDate(INT(ZENT(kobs+1,NCIDAT)),INT(ZENT(kobs+1,NCIETM)))),TabSlots))) THEN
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
!         & ZENT(kobs+1,NCIRLN),ZENT(kobs+1,NCIOTP),ZENT(kobs+1,NCIOCH), &
          & rtrash,ZENT(kobs+1,NCIOTP),ZENT(kobs+1,NCIOCH), &
          & ZENT(kobs+1,NCILAT),ZENT(kobs+1,NCILON),CLSID(kobs+1),       &
          & ZENT(kobs+1,NCIDAT),ZENT(kobs+1,NCIETM),ZENT(kobs+1,NCIALT), &
          & ZENT(kobs+1,NCINLV),ZENT(kobs+1,NCIRFL),ZENT(kobs+1,NCISTD), &
          & ((ztempo(jw,j),j=1,ilw),jw=1,INT(ZENT(kobs+1,NCINLV)))
      IF (.NOT.(VerifDate(ReturnDateArray(NewDate(INT(ZENT(kobs+1,NCIDAT)),INT(ZENT(kobs+1,NCIETM)))),TabSlots))) THEN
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
!         & ZENT(kobs+1,NCIRLN),ZENT(kobs+1,NCIOTP),ZENT(kobs+1,NCIOCH), &
          & rtrash,ZENT(kobs+1,NCIOTP),ZENT(kobs+1,NCIOCH), &
          & ZENT(kobs+1,NCILAT),ZENT(kobs+1,NCILON),CLSID(kobs+1),       &
          & ZENT(kobs+1,NCIDAT),ZENT(kobs+1,NCIETM),ZENT(kobs+1,NCIALT), &
          & ZENT(kobs+1,NCINLV),ZENT(kobs+1,NCIRFL),ZENT(kobs+1,NCISTD), &
          & (ZENTSUP(kobs+1,j),j=1,ilnsup+1),                        &
          & ((ZWAGON(kw+jw,j),j=1,ilw),jw=1,INT(ZENT(kobs+1,NCINLV)))
      IF (.NOT.(VerifDate(ReturnDateArray(NewDate(INT(ZENT(kobs+1,NCIDAT)),INT(ZENT(kobs+1,NCIETM)))),TabSlots))) THEN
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
  WRITE(cl_error,'("ERR : bator_lecobsoul : erreur ouverture ",A)') nomfic
  CALL Abor1(TRIM(cl_error))

902  CONTINUE
  WRITE(cl_error,'("ERR : bator_lecobsoul : erreur lecture OBSOUL ",I8)') jobs
  CALL Abor1(TRIM(cl_error))

903  CONTINUE
  CALL Abor1('ERR : bator_lecobsoul : nb wagon > valeur refdata')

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
! F. Guillaume  18/06/2010 call Abor1 instead using STOP
!-------------------------------------------------------------

  INTEGER(KIND=JPIM), INTENT(IN)    :: kfic
  INTEGER(KIND=JPIM)                :: ival, inbw, ilw, j, iotp, ioch, icodmes
  INTEGER(KIND=JPIM),DIMENSION(0:3) :: itb
  INTEGER(KIND=JPIM)                :: ilnsup, iretalloc
  CHARACTER(LEN=8)                  :: cval
  CHARACTER(LEN=17)                 :: nomfic
  CHARACTER(LEN=256)                :: cl_error
  REAL(KIND=JPRD)                   :: zval
  REAL(KIND=JPRD), ALLOCATABLE      :: ztval(:)
  REAL(KIND=JPRD)                   :: ZHOOK_HANDLE

! - 1 - ouverture du fichier issu de l'extraction
!       lecture initiale pour determiner le nb de donnees
!-------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('BATOR_LECOBSOUL0',0,ZHOOK_HANDLE)

  IF (TRIM(TREF_FICOBS(kfic)%nomfic) /= '') THEN
    WRITE(nomfic,'(A,".",A)') TRIM(TREF_FICOBS(kfic)%format),TRIM(TREF_FICOBS(kfic)%nomfic)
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
    IF (iretalloc /= 0) CALL Abor1('** ERROR : bator_lecobsoul0() cannot allocate memory for ztval(:)')
    OPEN (NULOBI,FILE=trim(nomfic),FORM='FORMATTED',STATUS='OLD',ERR=901)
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

  CLOSE(NULOBI)

  IF (LHOOK) CALL DR_HOOK('BATOR_LECOBSOUL0',1,ZHOOK_HANDLE)
  RETURN

!---------- Gestion des erreurs -------------------------------
901  continue
  WRITE(cl_error,'("ERR : bator_lecobsoul0 : erreur ouverture ",A)') nomfic
  CALL Abor1(TRIM(cl_error))

902  continue
  WRITE(cl_error,'("ERR : bator_lecobsoul : erreur lecture OBSOUL ",I8)') TREF_FICOBS(kfic)%nbobs
  CALL Abor1(TRIM(cl_error))

END SUBROUTINE bator_lecobsoul0

!===============================================================================

SUBROUTINE bator_lecbufr0(kfic)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/OBS    02/2005
!  Objet : lecture preliminaire 
!        F. Guillaume  18/06/2010 call Abor1 instead using STOP
!-------------------------------------------------------------

  INTEGER(KIND=JPIM), INTENT(IN) :: kfic
  INTEGER(KIND=JPIM)             :: iret, iword, inbloc, nulbufr
  REAL(KIND=JPRD)                :: ZHOOK_HANDLE
  CHARACTER(LEN=17)              :: nomfic
  CHARACTER(LEN=256)             :: cl_error

  IF (LHOOK) CALL DR_HOOK('BATOR_LECBUFR0',0,ZHOOK_HANDLE)
 
! lecture du bufr
!----------------------------------
  inbloc = 0
  iret   = 0
  WRITE(nomfic,'(A,".",A)') TRIM(TREF_FICOBS(kfic)%format),TRIM(TREF_FICOBS(kfic)%nomfic)
  CALL pbopen(nulbufr,TRIM(nomfic),'r',iret)
  IF (iret /= 0) CALL Abor1('ERR : lecbufr0  Pb ouverture ')
  iret = 0
100 continue
  CALL pbbufr(nulbufr,kbuff,jbyte,kbufl,iret)
  IF(iret == -1) GO TO 200
  IF(iret < -1) CALL Abor1('ERR : lecbufr0  Pb lecture pbbufr ')
  iret  = 0
  iword = kbufl/(jbpw/8)+1
  CALL bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  IF (iret /= 0) CALL Abor1('ERR : lecbufr0  Pb lecture bus012 ')
  iret   = 0
  inbloc = inbloc+ksup(6)
  GO TO 100
200 continue
  CALL pbclose(nulbufr,iret)

  IF(TREF_FICOBS(kfic)%nbwag < 0) THEN
    WRITE(cl_error,'("ERR : type bufr inconnu   cf refdata : ",A8)') TREF_FICOBS(kfic)%type
    CALL Abor1(TRIM(cl_error))
  ENDIF
  TREF_FICOBS(kfic)%nbsubset = 1
  IF (TREF_FICOBS(kfic)%type == 'radarv') THEN
    IF (ksup(6) > 1) inbloc = inbloc/ksup(6) ! cas des BUFR avec multiples subsets
    TREF_FICOBS(kfic)%nbsubset = inbloc
    inbloc                     = 1
  ENDIF
!FGFG
  IF (TREF_FICOBS(kfic)%type == 'gpssol') THEN
    inbloc = inbloc  + (INbAllowedGpssol * INBSLOT) ! rajouter le nombre d'obs active potentielles
  ENDIF
!FGFG
  inbloc                  = inbloc*TREF_FICOBS(kfic)%coobs
  TREF_FICOBS(kfic)%nbobs = inbloc
  TREF_FICOBS(kfic)%nbwag = inbloc*TREF_FICOBS(kfic)%nbwag*TREF_FICOBS(kfic)%nbsubset

  IF (LHOOK) CALL DR_HOOK('BATOR_LECBUFR0',1,ZHOOK_HANDLE)
  RETURN

! formats
!---------------------------------
702 format(/,'ERR : nb de wagon trop grand ',/)

END SUBROUTINE bator_lecbufr0

!===============================================================================

<<<<<<< HEAD
SUBROUTINE bator_lecgrib(kfic,nomfic,kobs,kw,AnalysisDate)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/OBS    07/2004
!          appel du programme de decodage ad-hoc
!  F. Guillaume  18/06/2010 call Abor1 instead using STOP
!-------------------------------------------------------------

  TYPE(TDate),INTENT(IN)            :: AnalysisDate
  INTEGER(KIND=JPIM), INTENT(IN)    :: kfic
  INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
  INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
  CHARACTER(LEN=256)                :: cl_error
  CHARACTER(LEN=*),intent(in)              :: nomfic
  REAL(KIND=JPRB)                   :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('BATOR_LECGRIB',0,ZHOOK_HANDLE)
 
! decodage du buffer
!---------------------
  SELECT CASE (TREF_FICOBS(kfic)%type)
    CASE ('sev')
      CALL bator_lgrib_sev(kobs,kw,AnalysisDate)
    CASE ('sevb')
      CALL bator_lgrib_sevb(kobs,kw,AnalysisDate)
    CASE DEFAULT
      WRITE(cl_error,'("ERR : type grib inconnu   cf refdata : ",A8)') TREF_FICOBS(kfic)%type
      CALL Abor1(TRIM(cl_error))
  END SELECT

  IF (LHOOK) CALL DR_HOOK('BATOR_LECGRIB',1,ZHOOK_HANDLE)
  RETURN

END SUBROUTINE bator_lecgrib

!===============================================================================

SUBROUTINE bator_lecgrib0(kfic)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/OBS    01/2006
!  Objet : lecture preliminaire 
!        F. Guillaume  18/06/2010 call Abor1 instead using STOP
!-------------------------------------------------------------

  INTEGER(KIND=JPIM), INTENT(IN) :: kfic
  INTEGER(KIND=JPIM)             :: iret, i1, nb1, i2, nb2, inbsaut, inbloc
  CHARACTER(LEN=12)              :: cgrid
  CHARACTER(LEN=256)             :: cl_error
  REAL(KIND=JPRB)                :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('BATOR_LECGRIB0',0,ZHOOK_HANDLE)

  inbsaut = 1

  IF (TREF_FICOBS(kfic)%nbwag < 0) THEN
    WRITE(cl_error,'("ERR : type GRIB inconnu   cf refdata : ",A8)') TREF_FICOBS(kfic)%type
    CALL Abor1(TRIM(cl_error))
  ENDIF
  SELECT CASE (TREF_FICOBS(kfic)%type)
    CASE ('sev')
      cgrid   = 'SPACEMS08'
      i1      = 2
      i2      = 3
      inbsaut = NFREQ_SEV
      CALL rgb_init(iret)
      IF (iret < 0) THEN
        WRITE(cl_error,'("ERR : lecgrib0/rgb_init  iret = ",I3)') iret
        CALL Abor1(TRIM(cl_error))
      ENDIF
      CALL rgb_getparam(cgrid,i1,nb1,iret)
      nb1 = INT(nb1/inbsaut)
      IF (iret < 0) THEN
        WRITE(cl_error,'("ERR : lecgrib0/rgb_getparam",I2," iret=",I3)') i1,iret
        CALL Abor1(TRIM(cl_error))
      ENDIF
      CALL rgb_getparam(cgrid,i2,nb2,iret)
      nb2 = INT(nb2/inbsaut)
      IF (iret < 0) THEN
        WRITE(cl_error,'("ERR : lecgrib0/rgb_getparam",I2," iret=",I3)') i2,iret
        CALL Abor1(TRIM(cl_error))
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

END SUBROUTINE bator_lecgrib0

!===============================================================================
SUBROUTINE bator_lechdf5(kfic,kobs,kw)

!-------------------------------------------------------------
!  M. Ridal    03/2012
!          
!-------------------------------------------------------------

  INTEGER(KIND=JPIM), INTENT(IN)    :: kfic
  INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs
  INTEGER(KIND=JPIB), INTENT(INOUT) :: kw
  CHARACTER(len=13)                 :: nomfic
  REAL(KIND=JPRB)                   :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('BATOR_LECHDF5',0,ZHOOK_HANDLE)
 
! Decode HDF5 files
!---------------------
  WRITE(nomfic,'(''HDF5.'',a8)') TREF_FICOBS(kfic)%nomfic
  write(batout, *) 'nomfic = ', nomfic,kobs,kw

  SELECT CASE (TREF_FICOBS(kfic)%type)
    CASE ('baltrad')
      CALL bator_lhdf5_radar(trim(nomfic),kobs,kw,kfic)
    CASE DEFAULT
      WRITE(BATOUT,701) TREF_FICOBS(kfic)%type
      STOP 1
  END SELECT

  IF (LHOOK) CALL DR_HOOK('BATOR_LECHDF5',1,ZHOOK_HANDLE)
  RETURN

! formats
!---------------------------------
701 format(/,'ERR : type bufr inconnu   cf refdata : ',a8,/)

END SUBROUTINE bator_lechdf5

!===============================================================================
SUBROUTINE bator_lechdf50(kfic)

!-------------------------------------------------------------
!  M. Ridal       03/2012
!  Objet : lecture preliminaire 
!-------------------------------------------------------------

  INTEGER(KIND=JPIM), INTENT(IN) :: kfic
  INTEGER(KIND=JPIM)             :: tmpxsize, tmpysize
  INTEGER(KIND=JPIM)             :: datasets,qualitysets, elevnumber
  INTEGER(KIND=JPIM)             :: tmpxsize_fin, tmpysize_fin
  CHARACTER(LEN=13)              :: nomfic  
  character(len=16)              :: elevnamewhere
  REAL(KIND=JPRB)                :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('BATOR_LECHDF50',0,ZHOOK_HANDLE)

  IF (TREF_FICOBS(kfic)%nbwag < 0) THEN
    WRITE(BATOUT,701) TREF_FICOBS(kfic)%type
    STOP 1
  ENDIF
  SELECT CASE (TREF_FICOBS(kfic)%type)
  CASE ('baltrad')
     WRITE(nomfic,'(''HDF5.'',a8)') TREF_FICOBS(kfic)%nomfic

     datasets     = 0
     qualitysets  = 0
     tmpxsize_fin = 0
     tmpysize_fin = 0
     tmpxsize     = 0
     tmpysize     = 0

     ! Get information about number of elevations in the file
     call read_hdf5_elevationinfo(trim(nomfic),"/",datasets,qualitysets)

! MDA added this in an effort to fix the problem with polish radar data! tmp fix
!     if (datasets .ge. 10) then
!      datasets=9
!     end if     
     
     ! Get the largest number of bins and rays
     do elevnumber=1,datasets
        if(elevnumber .lt. 10) then
           write(elevnamewhere,1114) elevnumber
        else
           write(elevnamewhere,1124) elevnumber
        end if
        
        call read_hdf5_attribute_int(trim(nomfic),elevnamewhere,"nbins", 1, tmpxsize)
        call read_hdf5_attribute_int(trim(nomfic),elevnamewhere,"nrays", 1, tmpysize)
        
        if(tmpxsize > tmpxsize_fin) tmpxsize_fin=tmpxsize
        if(tmpysize > tmpysize_fin) tmpysize_fin=tmpysize
     enddo
!     TREF_FICOBS(kfic)%ilwag = datasets
  END SELECT

  TREF_FICOBS(kfic)%coobs = tmpxsize_fin*tmpysize_fin
  TREF_FICOBS(kfic)%nbobs = tmpxsize_fin*tmpysize_fin
  TREF_FICOBS(kfic)%nbsubset = datasets
  TREF_FICOBS(kfic)%nbwag = tmpxsize_fin*tmpysize_fin*TREF_FICOBS(kfic)%nbwag*TREF_FICOBS(kfic)%nbsubset

  WRITE(BATOUT,601) nomfic,tmpxsize_fin*tmpysize_fin,TREF_FICOBS(kfic)%nbwag

IF (LHOOK) CALL DR_HOOK('BATOR_LECHDF50',1,ZHOOK_HANDLE)
RETURN

!  formats
!---------------------------------
601 format(/,'fichier hdf5 ',a15,' : INBOBS = ',i8,' INBWAG = ',i8)
701 format(/,'ERR : type hdf5 inconnu   cf refdata : ',a8,/)
1114 format('dataset',i1.0,'/where')
1124 format('dataset',i2.0,'/where')

END SUBROUTINE bator_lechdf50

=======
>>>>>>> mf-CY46T1_bf.02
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
!   chanp 4  :format du message                    : LN_DIAP(x)%ifmt_mes
!   champ 5 : numero de variable                   : LN_DIAP(x)%ivarno
!   champ 6 : indicatif                            : LN_DIAP(x)%cident
!   champ 7 : date - non utilise                   : pas lu
! facultatif
!   champ 8 : code indicatif de ce qui suit
!     PROF2 definition de 3 couches avec 2 niveaux de pression
!   suite des infos
!     PROF2 -> xxxx xxxx x x x xxxx=pression x=1 (action) Hxx
!        Hxx xx= heure reseau  facultatif
!-------------------------------------------------------------
! Modifications 
!    09/02/2000 : D. Puech : changement liste noire 
!        ajout de la valeur du code message dans LISTE_NOIRE_DIAP
!    18/12/2014 : F. Guillaume : ajout du format de message
!        dans LISTE_NOIRE_DIAP
!-------------------------------------------------------------

  INTEGER(KIND=JPIM) :: ivg, j, il, iversion
  CHARACTER(LEN=180) :: chaine
  CHARACTER(LEN=250) :: chain0
  REAL(KIND=JPRD)    :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('BATOR_LECLNDIAP',0,ZHOOK_HANDLE)
  NBLNDIAP(:)        = 0
  LN_DIAP(:)%iaction  = 0 ! blacklistage
  LN_DIAP(:)%ifmt_mes = -1
  LN_DIAP(:)%code    = ''
  LN_DIAP(:)%cident  = ''
  DO j=1,20
    LN_DIAP(:)%vref(j) = -1
  ENDDO
  il = 0
  iversion = 0

! - 1 - ouverture/lecture du fichier LISTE_NOIRE_DIAP
!-------------------------------------------------------------
  OPEN (NULFLN,FILE='LISTE_NOIRE_DIAP',FORM='FORMATTED',STATUS='OLD',IOSTAT=ivg)
 
  IF (ivg /= 0) THEN
    WRITE (BATOUT,*) ' Warning : Ouverture LISTE_NOIRE_DIAP impossible.'
  ELSE
!FGFG
    DO WHILE (ivg == 0) ! lecture du fichier
      READ (NULFLN,'(250a)',IOSTAT=ivg) chain0
      IF ( ivg /= 0 ) CYCLE
      IF (il == 0 .AND. iversion == 0) THEN
        IF (chain0(1:8) == 'LNDIAP V') THEN
          READ(chain0(9:11),'(I3)') iversion
          WRITE(BATOUT,'("*** INFO - BATOR : LISTE_NOIRE_DIAP version ",I3)') iversion
          CYCLE
        ELSE
          WRITE(BATOUT,'("*** INFO - BATOR : LISTE_NOIRE_DIAP ancienne version")')
          REWIND(NULFLN)
        ENDIF
      ENDIF
      il=il+1
      SELECT CASE (iversion)
      CASE (0)  ! ancienne version
        READ (chain0,'(i2,1x,10x,1x,i3,1x,i3,1x,a8,1x,8x,1x,180a)',IOSTAT=ivg) &
            & LN_DIAP(il)%iotp,                 &! type d'observation (NCMOTP)
            & LN_DIAP(il)%icodmes,              &! code message (NCMOCH)
            & LN_DIAP(il)%ivarno,               &! numero de variable (NCMVNM)
            & LN_DIAP(il)%cident,               &! indicatif 
            & chaine  
      CASE(1)   ! nouvelle version (40_op2)
        READ (chain0,'(i2,1x,10x,1x,i3,1x,i2,1x,i3,1x,a8,1x,8x,1x,180a)',IOSTAT=ivg) &
            & LN_DIAP(il)%iotp,                 &! type d'observation (NCMOTP)
            & LN_DIAP(il)%icodmes,              &! code message (NCMOCH)
            & LN_DIAP(il)%ifmt_mes,             &! format de message
            & LN_DIAP(il)%ivarno,               &! numero de variable (NCMVNM)
            & LN_DIAP(il)%cident,               &! indicatif 
            & chaine
      CASE DEFAULT
        CALL Abor1(' ERR : Unknown version for LISTE_NOIRE_DIAP.')
      END SELECT
      IF (ivg /= 0) CYCLE
      NBLNDIAP(LN_DIAP(il)%iotp) = NBLNDIAP(LN_DIAP(il)%iotp) + 1
      IF ((chaine(1:1) /= '').AND.(chaine(1:1) /= '!')) CALL bator_leclnchaine(chaine,il,0)  
    ENDDO
    IF ( ivg > 0 ) CALL Abor1(' ERR : pb de format sur LISTE_NOIRE_DIAP.')
  ENDIF
  CLOSE (NULFLN)
!FGFG

  IF (LHOOK) CALL DR_HOOK('BATOR_LECLNDIAP',1,ZHOOK_HANDLE)
  RETURN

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
!        F. Guillaume  18/06/2010 call Abor1 instead using STOP
!        F. Guillaume 06/12/2010 nouvelle version de liste_loc avec lecture
!                                du sous-centre producteur
!--------------------------------------------------------------------------------------

  CHARACTER(LEN=180) :: chaine
  CHARACTER(LEN=1)   :: cc
  CHARACTER(LEN=3)   :: cvarno
  CHARACTER(LEN=250) :: chain0
  INTEGER(KIND=JPIM) :: il,ivg,j,iversion
  REAL(KIND=JPRD)    :: ZHOOK_HANDLE
 
  IF (LHOOK) CALL DR_HOOK('BATOR_LECLLOC',0,ZHOOK_HANDLE)
  LELIM            = .FALSE.
  LN_LOC(:)%code   = ''
  LN_LOC(:)%cident = ''
  LN_LOC(:)%ivarno = -999
  DO j=1,20
    LN_LOC(:)%vref(j) = 0
  ENDDO
  il       = 0
  ivg      = 0
  iversion = 0
  OPEN (NULFLN,FILE='LISTE_LOC',FORM='FORMATTED',STATUS='OLD',IOSTAT=ivg)

  IF  (ivg /= 0) THEN
    WRITE (BATOUT,*) ' Warning : pas de fichier LISTE_LOC.' 
  ELSE
    DO WHILE (ivg == 0) ! lecture du fichier
      READ (NULFLN,'(250a)',IOSTAT=ivg) chain0
      IF ( ivg /= 0 ) CYCLE
      IF (chain0(1:6) == 'LLOC V') THEN
        READ(chain0(7:9),'(I3)') iversion
        WRITE(BATOUT,'("*** INFO - BATOR : LISTE_LOC version ",I3)') iversion
        CYCLE
      ENDIF
      IF ((chain0(1:1)=="!").OR.(chain0(1:1)=="x")) CYCLE
      il = il+1
! lecture des donnees obligatoires
!------------------------------------
      SELECT CASE (iversion)
      CASE (0)  ! ancienne version
        READ (chain0,'(a1,i3,i4,a9,i4,1x,a3,1x,180a)',IOSTAT=ivg) cc, &
             & LN_LOC(il)%iotp,LN_LOC(il)%icodmes,LN_LOC(il)%cident,LN_LOC(il)%iprod, &
             & cvarno, chaine
      CASE(1)   ! nouvelle version (36t1_op2)
        READ (chain0,'(a1,i3,i4,a9,i4,i4,1x,a3,1x,180a)',IOSTAT=ivg) cc, &
             & LN_LOC(il)%iotp,LN_LOC(il)%icodmes,LN_LOC(il)%cident,LN_LOC(il)%iprod,LN_LOC(il)%iprod_sec, &
             & cvarno, chaine
      CASE DEFAULT
        CALL Abor1(' ERR : Unknown version for LISTE_LOC.')
      END SELECT
      IF (ivg /= 0) CYCLE
      IF (cvarno /= '   ') READ(cvarno,'(i3)') LN_LOC(il)%ivarno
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
      IF ((chaine(1:1) /= '').AND.(chaine(1:1) /= '!')) CALL bator_leclnchaine(chaine,il,1)  
    ENDDO 
    IF ( ivg > 0 ) CALL Abor1(' ERR : pb de format sur LISTE_LOC.')
  ENDIF
  CLOSE(NULFLN)
  NBLOCMAX = il

  IF (LHOOK) CALL DR_HOOK('BATOR_LECLLOC',1,ZHOOK_HANDLE)
  RETURN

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
  REAL(KIND=JPRD)           :: ZHOOK_HANDLE
 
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

!**************************************************************************************************
! Subroutine/Function | ReadBatormap
! Source Filename     | bator_lecture_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 04/04/2016
!--------------------------------------------------------------------------------------------------
! Description : read batormap file to get observational files to read.
!--------------------------------------------------------------------------------------------------
! Global Variables : 
!                    
!--------------------------------------------------------------------------------------------------
! History :
!           04/04/2016 Guillaume F. : version 1.0
!           26/07/2017 Guillaume F. : change test for inbfic
!**************************************************************************************************

SUBROUTINE ReadBatormap(inbfic)
  INTEGER(KIND=jpim), INTENT(OUT)  :: inbfic
  INTEGER(KIND=jpim)               :: iret
  CHARACTER(LEN=8)                 :: poub
  CHARACTER(LEN=256)               :: cl_error
  REAL(KIND=jprd)                  :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('BATOR_ReadBatormap',0,ZHOOK_HANDLE)
  inbfic = 0

  OPEN(NULOBI,FILE='batormap',FORM='FORMATTED',STATUS='OLD',IOSTAT=iret)
  IF (iret /=0) CALL Abor1('** ERROR - BATOR : cannot open batormap file')

  DO WHILE (iret == 0 .AND. inbfic <= size(TREF_FICOBS))
    inbfic = inbfic + 1
    READ(NULOBI,*,IOSTAT=iret) poub, TREF_FICOBS(inbfic)%nomfic, &
                             & TREF_FICOBS(inbfic)%format,TREF_FICOBS(inbfic)%type
    SELECT CASE (iret)
    CASE (:-1)
      inbfic = inbfic - 1
    CASE (1:)
      WRITE(cl_error,'("** ERROR - BATOR : ReadBatormap() ",I2," line incorrect.")') inbfic
      CALL Abor1(TRIM(cl_error))
    CASE DEFAULT
      CALL bator_initlong(TREF_FICOBS(inbfic)%format,TREF_FICOBS(inbfic)%type, &
                        & TREF_FICOBS(inbfic)%coobs,TREF_FICOBS(inbfic)%nbwag, &    ! "dim1" des tableaux Z*
                        & TREF_FICOBS(inbfic)%ilwag,TREF_FICOBS(inbfic)%ilsup)      ! dim2 des tableaux 
      IF (COUNT(TREF_FICOBS(:)%format == 'GRIB') > 1)  CALL Abor1('** ERROR - BATOR : Only one GRIB file is allowed.')
    END SELECT
  ENDDO
  CLOSE(NULOBI)


  IF (LHOOK) CALL DR_HOOK('BATOR_ReadBatormap',1,ZHOOK_HANDLE)

END SUBROUTINE ReadBatormap

!=============================================================
!  D. Puech   CNRM/GMAP/AAD    11/2005
! 
!  elim  LAMFLAG et ZENT(jobs,15)==1  (idem zone)
!        ou lecture LISTE_LOC (E)        
!  F.Guillaume 14/12/2010 rajout du sous-centre producteur
!=============================================================

SUBROUTINE bator_elim

#include "bator_fonction.func.h"

  INTEGER(KIND=JPIM)                     :: jobs, iotp, icodmes, iprod, iprod_sec, inlv, inbniv
  INTEGER(KIND=JPIM),DIMENSION(NBLOCMAX) :: itlnloc
  INTEGER(KIND=JPIM)                     :: ilnlocw, ivref, iovnm, ioecr
  INTEGER(KIND=JPIB)                     :: iwecr, iw0, jw
  REAL(KIND=JPRD)                        :: vppp
  REAL(KIND=JPRD)                        :: ZHOOK_HANDLE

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
    iprod_sec = INT(ZENT(jobs,NCIOCH))/1000000
    inlv  = INT(ZENT(jobs,NCINLV))  
    CALL bator_saisielnloc(-1,iotp,icodmes,CLSID(jobs),iprod,iprod_sec,itlnloc)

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

!**************************************************************************************************
! Subroutine/Function | ReadNetcdfConfig
! Source Filename     | bator_lecture_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 31/07/2015
!--------------------------------------------------------------------------------------------------
! Description : read configuration file 'param.cfg' allowing a correct decoding for NETCDF files.
!               (Lines in 'param.cfg' file can be up to 255 characters long)
!--------------------------------------------------------------------------------------------------
! Global Variables : 
!                    
!--------------------------------------------------------------------------------------------------
! History :
!          -
!**************************************************************************************************
SUBROUTINE ReadNetcfdConfig()

  REAL(KIND=jprd)                               :: zhook_handle
  INTEGER(KIND=jpim)                            :: i_Bloc
  INTEGER(KIND=jpim),PARAMETER                  :: iunitficfg = 15
  INTEGER(KIND=jpim)                            :: iret, iretalloc, i
  INTEGER(KIND=jpim)                            :: idim_dim, idim_gatt, idim_var, inb_chan
  INTEGER(KIND=jpim)                            :: ictrlnbdim, ictrlnbgatt, ictrlnbvar, ictrlnbchan
  CHARACTER(LEN=15)                             :: cquoi
  CHARACTER(LEN=nf90_max_name)                  :: cqui
  CHARACTER(LEN=255)                            :: crecord
  CHARACTER(LEN=249)                            :: csensor
  CHARACTER(LEN=256)                            :: cl_error

  IF (lhook) CALL Dr_Hook('ReadNetcdfConfig',0,zhook_handle)

  iret    = 0
  crecord = ""
  i_Bloc  = 0

  OPEN(iunitficfg,FILE='param.cfg',ACTION='read',FORM='formatted',STATUS='old',IOSTAT=iret)
  IF (iret /= 0) CALL abor1("** ERROR : ReadNetcdfConfig() can't find param.cfg file")

  DO WHILE (iret == 0 .AND. i_Bloc < INbTypeNetcdf)
    READ(iunitficfg,FMT='(a255)',IOSTAT=iret) crecord
    IF (crecord(1:6) == 'NETCDF') THEN
      csensor = TRIM(ADJUSTL(crecord(7:255)))
      i_Bloc  = i_Bloc + 1
      READ(iunitficfg,*,IOSTAT=iret) idim_dim, idim_gatt, idim_var, inb_chan
      IF (iret /= 0 .OR. idim_dim <= 0 .OR. idim_gatt < 0 .OR. idim_var <= 0 .OR. inb_chan < 0) THEN
        WRITE(cl_error,'("** ERROR : ReadNetcdfConfig() ",I3," description block is incorrect.")') i_Bloc
        CALL Abor1(TRIM(cl_error))
      ENDIF
      ALLOCATE(netconfig(i_Bloc)%Dimension(idim_dim),STAT=iretalloc)
      IF (iretalloc /=0) CALL Abor1("** ERROR : ReadNetcdfConfig() can't allocate netconfig%Dimension(:)")
      netconfig(i_Bloc)%Dimension(:) = ''
      IF (idim_gatt > 0) THEN
        ALLOCATE(netconfig(i_Bloc)%GenAttrib(idim_gatt),STAT=iretalloc)
        IF (iretalloc /=0) CALL Abor1("** ERROR : ReadNetcdfConfig() can't allocate netconfig%GenAttrib(:)")
        netconfig(i_Bloc)%GenAttrib(:) = ''
      ENDIF
      ALLOCATE(netconfig(i_Bloc)%Variable(idim_var+inb_chan),STAT=iretalloc)
      IF (iretalloc /=0) CALL Abor1("** ERROR : ReadNetcdfConfig() can't allocate netconfig%Variable(:)")
      netconfig(i_Bloc)%Variable(:) = ''

      ictrlnbdim                      = 0
      ictrlnbgatt                     = 0
      ictrlnbvar                      = 0
      ictrlnbchan                     = 0
      netconfig(i_Bloc)%ssensor(1:16) = csensor(1:16)
      netconfig(i_bloc)%NbChannels    = inb_chan

      DO i=1,(idim_dim+idim_gatt+idim_var+inb_chan)
        READ(iunitficfg,FMT='(a255)',IOSTAT=iret) crecord
        IF (iret /=0 .OR. crecord(1:7) == '/NETCDF') THEN
          WRITE(cl_error,'("** ERROR : ReadNetcdfConfig() description block incorrect for ",I3)') i_Bloc
          CALL Abor1(TRIM(cl_error))
        ENDIF
        READ(crecord,*) cquoi,cqui
        SELECT CASE (TRIM(ADJUSTL(cquoi)))
        CASE('dimension')
          ictrlnbdim = ictrlnbdim + 1
          IF (ictrlnbdim > idim_dim) THEN
            WRITE(cl_error,'("** ERROR :  ReadNetcdfConfig() nombre de dimensions incorrect pour ",I3)') i_Bloc
            CALL Abor1(TRIM(cl_error))
          ENDIF
          netconfig(i_Bloc)%Dimension(ictrlnbdim) = cqui
        CASE('genattrib')
          ictrlnbgatt = ictrlnbgatt + 1
          IF (ictrlnbgatt > idim_gatt) THEN
            WRITE(cl_error,'("** ERROR :  ReadNetcdfConfig() nombre d''attributs generaux incorrect pour ",I3)') i_Bloc
            CALL Abor1(TRIM(cl_error))
          ENDIF
          netconfig(i_Bloc)%GenAttrib(ictrlnbgatt) = cqui
        CASE('variable')
          ictrlnbvar = ictrlnbvar + 1
          IF (ictrlnbvar > idim_var) THEN
            WRITE(cl_error,'("** ERROR :  ReadNetcdfConfig() nombre de variables incorrect pour ",I3)') i_Bloc
            CALL Abor1(TRIM(cl_error))
          ENDIF
          netconfig(i_Bloc)%Variable(ictrlnbvar+ictrlnbchan) = cqui
        CASE('channel')
          ictrlnbchan = ictrlnbchan + 1
          IF (ictrlnbchan > inb_chan) THEN
            WRITE(cl_error,'("** ERROR :  ReadNetcdfConfig() nombre de canaux incorrect pour ",I3)') i_Bloc
            CALL Abor1(TRIM(cl_error))
          ENDIF
          netconfig(i_Bloc)%Variable(ictrlnbvar+ictrlnbchan) = cqui
        CASE DEFAULT
          WRITE(cl_error,'("** ERROR : ReadNetcdfConfig() unknown key ",A," in description block for ",I3)') TRIM(cquoi), i_Bloc
          CALL Abor1(TRIM(cl_error))
        END SELECT
      ENDDO
      READ(iunitficfg,FMT='(a255)',IOSTAT=iret) crecord
      IF (iret >0 .OR. crecord(1:7) /= '/NETCDF') THEN
        WRITE(cl_error,'("** ERROR : ReadNetcdfConfig() description block incorrect for ",I3)') i_Bloc
        CALL Abor1(TRIM(cl_error))
      ENDIF
      IF (ictrlnbdim /= idim_dim .OR. ictrlnbgatt /= idim_gatt .OR. ictrlnbvar /= idim_var .OR. ictrlnbchan /= inb_chan) THEN
        WRITE(cl_error,'("** ERROR : ReadBufrConfig() description block incorrect for ",I3)') i_Bloc
        CALL Abor1(TRIM(cl_error))
      ENDIF
    ENDIF
  ENDDO

  CLOSE(iunitficfg)
  WRITE(batout, '("*** INFO - BATOR : template NETCDF prevus = ",I3,", lus = ",i3)') INbTypeNetcdf, i_Bloc
  INbTypeNetcdf = i_Bloc
  WRITE(batout,'("*** INFO - BATOR : Lecture de param.cfg pour NETCDF OK.")')

  IF (lhook) CALL Dr_Hook('ReadNetcdfConfig',1,zhook_handle)

END SUBROUTINE ReadNetcfdConfig


!**************************************************************************************************
! Subroutine/Function | ReadHdf5Config
! Source Filename     | bator_lecture_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 20/07/2016
!--------------------------------------------------------------------------------------------------
! Description : read configuration file 'param.cfg' allowing a correct decoding for HDF5 files.
!               (Lines in 'param.cfg' file can be up to 255 characters long)
!--------------------------------------------------------------------------------------------------
! Global Variables : 
!                    
!--------------------------------------------------------------------------------------------------
! History :
!          -
!**************************************************************************************************
SUBROUTINE ReadHdf5Config()

<<<<<<< HEAD
  REAL(KIND=jprb)                               :: zhook_handle
=======
  REAL(KIND=jprd)                               :: zhook_handle
>>>>>>> mf-CY46T1_bf.02
  INTEGER(KIND=jpim)                            :: i_Bloc
  INTEGER(KIND=jpim),PARAMETER                  :: iunitficfg = 15
  INTEGER(KIND=jpim)                            :: iret, iretalloc, i
  INTEGER(KIND=jpim)                            :: idim_gatt, idim_ggrp, idim_dset
  INTEGER(KIND=jpim)                            :: ictrlnbgatt, ictrlnbggrp, ictrlnbdset
  INTEGER(KIND=jpim)                            :: ind1
  CHARACTER(LEN=15)                             :: cquoi
  CHARACTER(LEN=1024)                           :: cqui
  CHARACTER(LEN=255)                            :: crecord
  CHARACTER(LEN=250)                            :: csensor
  CHARACTER(LEN=256)                            :: cl_error

  IF (lhook) CALL Dr_Hook('ReadHdf5Config',0,zhook_handle)

  iret    = 0
  crecord = ""
  i_Bloc  = 0
  OPEN(iunitficfg,FILE='param.cfg',ACTION='read',FORM='formatted',STATUS='old',IOSTAT=iret)
  IF (iret /= 0) CALL abor1("** ERROR : ReadHdf5Config() can't find param.cfg file")

  DO WHILE (iret == 0 .AND. i_Bloc < INbTypeHdf5)
    READ(iunitficfg,FMT='(a255)',IOSTAT=iret) crecord
    IF (crecord(1:4) == 'HDF5') THEN
      csensor = TRIM(ADJUSTL(crecord(5:255)))
      i_Bloc  = i_Bloc + 1
      READ(iunitficfg,*,IOSTAT=iret) idim_gatt, idim_ggrp, idim_dset
      IF (iret /= 0 .OR. idim_gatt < 0 .OR. idim_ggrp < 0 .OR. idim_dset < 0) THEN
        WRITE(cl_error,'("** ERROR : ReadHdf5Config() ",I3," description block is incorrect.")') i_Bloc
        CALL Abor1(TRIM(cl_error))
      ENDIF
      IF (idim_gatt > 0) THEN
        ALLOCATE(hdfconfig(i_Bloc)%GenAttrib(idim_gatt),STAT=iretalloc)
        IF (iretalloc /=0) CALL Abor1("** ERROR : ReadHdf5Config() can't allocate hdfconfig%GenAttrib(:)")
      ENDIF
      IF (idim_ggrp > 0) THEN
        ALLOCATE(hdfconfig(i_Bloc)%Group(idim_ggrp),STAT=iretalloc)
        IF (iretalloc /=0) CALL Abor1("** ERROR : ReadHdf5Config() can't allocate hdfconfig%Group(:)")
      ENDIF
      IF (idim_dset > 0) THEN
        ALLOCATE(hdfconfig(i_Bloc)%Dataset(idim_dset),STAT=iretalloc)
        IF (iretalloc /=0) CALL Abor1("** ERROR : ReadHdf5Config() can't allocate hdfconfig%Dataset(:)")
      ENDIF

      ictrlnbgatt                     = 0
      ictrlnbggrp                     = 0
      ictrlnbdset                     = 0
      hdfconfig(i_Bloc)%ssensor(1:16) = csensor(1:16)

      DO i=1,(idim_gatt+idim_ggrp+idim_dset)
        READ(iunitficfg,FMT='(a255)',IOSTAT=iret) crecord
        IF (iret /=0 .OR. crecord(1:5) == '/HDF5') THEN
          WRITE(cl_error,'("** ERROR : ReadHdf5Config() description block incorrect for ",I3)') i_Bloc
          CALL Abor1(TRIM(cl_error))
        ENDIF
        READ(crecord,*) cquoi,ind1,cqui
        SELECT CASE (TRIM(ADJUSTL(cquoi)))
        CASE('genattrib')
          ictrlnbgatt = ictrlnbgatt + 1
          IF (ictrlnbgatt > idim_gatt) THEN
            WRITE(cl_error,'("** ERROR :  ReadHdf5Config() nombre d''attributs generaux incorrect pour ",I3)') i_Bloc
            CALL Abor1(TRIM(cl_error))
          ENDIF
          hdfconfig(i_Bloc)%GenAttrib(ictrlnbgatt)%Label  = cqui
        CASE('groupe')
          ictrlnbggrp = ictrlnbggrp + 1
          IF (ictrlnbggrp > idim_ggrp) THEN
            WRITE(cl_error,'("** ERROR :  ReadHdf5Config() nombre de groupes incorrect pour ",I3)') i_Bloc
            CALL Abor1(TRIM(cl_error))
          ENDIF
          IF (ANY(ABS(ind1) == ABS(hdfconfig(i_Bloc)%Group(:)%Num))) THEN
            WRITE(cl_error,'("** ERROR :  ReadHdf5Config() numero de groupe duplique pour le bloc ",I3)') i_Bloc
            CALL Abor1(TRIM(cl_error))
          ENDIF
          hdfconfig(i_Bloc)%Group(ictrlnbggrp)%Label  = cqui
          hdfconfig(i_Bloc)%Group(ictrlnbggrp)%Num    = ind1
        CASE('dataset')
          ictrlnbdset = ictrlnbdset + 1
          IF (ictrlnbdset > idim_dset) THEN
            WRITE(cl_error,'("** ERROR :  ReadHdf5Config() nombre de dataset incorrect pour ",I3)') i_Bloc
            CALL Abor1(TRIM(cl_error))
          ENDIF
          IF (ANY(ABS(ind1) == ABS(hdfconfig(i_Bloc)%Dataset(:)%Num))) THEN
            WRITE(cl_error,'("** ERROR :  ReadHdf5Config() numero de dataset duplique pour le bloc ",I3)') i_Bloc
            CALL Abor1(TRIM(cl_error))
          ENDIF
          hdfconfig(i_Bloc)%Dataset(ictrlnbdset)%Label  = cqui
          hdfconfig(i_Bloc)%Dataset(ictrlnbdset)%Num    = ind1
        CASE DEFAULT
          WRITE(cl_error,'("** ERROR : ReadHdf5Config() unknown key in description block for ",I3)') i_Bloc
          CALL Abor1(TRIM(cl_error))
        END SELECT
      ENDDO
      READ(iunitficfg,FMT='(a255)',IOSTAT=iret) crecord
      IF (iret >0 .OR. crecord(1:5) /= '/HDF5') THEN
        WRITE(cl_error,'("** ERROR : ReadHdf5Config() description block incorrect for ",I3)') i_Bloc
        CALL Abor1(TRIM(cl_error))
      ENDIF
      IF (ictrlnbgatt /= idim_gatt .OR. ictrlnbggrp /= idim_ggrp .OR. ictrlnbdset /= idim_dset) THEN
        WRITE(cl_error,'("** ERROR : ReadHdf5Config() description block incorrect for ",I3)') i_Bloc
        CALL Abor1(TRIM(cl_error))
      ENDIF
    ENDIF
  ENDDO

  CLOSE(iunitficfg)
  WRITE(batout, '("*** INFO - BATOR : template HDF5 prevus = ",I3,", lus = ",i3)') INbTypeHdf5, i_Bloc
  INbTypeHdf5 = i_Bloc
  WRITE(batout,'("*** INFO - BATOR : Lecture de param.cfg pour HDF5 OK.")')
  IF (lhook) CALL Dr_Hook('ReadHdf5Config',1,zhook_handle)

END SUBROUTINE ReadHdf5Config

!**************************************************************************************************
! Subroutine/Function | ReadBufrConfig
! Source Filename     | bator_lecture_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 08/07/2010
!--------------------------------------------------------------------------------------------------
! Description : read configuration file 'param.cfg' allowing a correct decoding for BUFR products.
!               (Lines in 'param.cfg' file can be up to 255 characters long)
!--------------------------------------------------------------------------------------------------
! Global Variables : tconfig (bator_module.F90)
!                    INbTypeBufr (bator_module.F90 - can be previously initialized via namelist)
!--------------------------------------------------------------------------------------------------
! History :
!          -
!**************************************************************************************************
SUBROUTINE ReadBufrConfig()

  INTEGER(KIND=jpim)                            :: i_Bloc
  INTEGER(KIND=jpim),PARAMETER                  :: iunitficfg = 15
  CHARACTER(LEN=255)                            :: crecord
  CHARACTER(LEN=250)                            :: csensor
  CHARACTER(LEN=256)                            :: cl_error
  CHARACTER(LEN=15)                             :: cquoi
  INTEGER(KIND=jpim)                            :: iret, iretalloc, ind1, ind2, i
  INTEGER(KIND=jpim)                            :: ictrlnbcheck , ictrlnboffset, ictrlnbval, ictrlnbctrl
  INTEGER(KIND=jpim)                            :: idimctrlcodage, idimcheck, idimoffset, idimindice, idimtab
  INTEGER(KIND=jpim),DIMENSION(:,:),ALLOCATABLE :: itab
  REAL(KIND=jprd)                               :: zhook_handle

  IF (lhook) CALL Dr_Hook('ReadBufrConfig',0,zhook_handle)

  crecord = ""
  i_Bloc = 0
  
  OPEN(iunitficfg,FILE='param.cfg',ACTION='read',FORM='formatted',STATUS='old',IOSTAT=iret)
  IF (iret /= 0) CALL abor1("** ERROR : ReadBufrConfig() can't find param.cfg file")

    DO WHILE (iret == 0 .AND. i_Bloc < INbTypeBufr)
      READ(iunitficfg,FMT='(a255)',IOSTAT=iret) crecord
      IF (crecord(1:5) == 'BEGIN' .OR. crecord(1:4) == 'BUFR') THEN
        csensor = TRIM(ADJUSTL(crecord(INDEX(crecord,' '):255)))
        i_Bloc  = i_Bloc + 1
        READ(iunitficfg,*,IOSTAT=iret) idimctrlcodage,idimcheck,idimoffset,idimtab
        IF (iret /= 0 .OR. idimctrlcodage <= 0 .OR. idimcheck < 0 .OR. idimoffset < 0 .OR. idimtab < 0) THEN
          WRITE(cl_error,'("** ERROR : ReadBufrConfig() ",I3," description block is incorrect.")') i_Bloc
          CALL Abor1(TRIM(cl_error))
        ENDIF
        ALLOCATE(tconfig(i_Bloc)%ictrlcodage(idimctrlcodage),STAT=iretalloc)
        IF (iretalloc /=0) CALL Abor1("** ERROR : ReadBufrConfig() can't allocate tconfig%ictrlcodage(:)")
        tconfig(i_Bloc)%ictrlcodage(:) = -1
        IF (idimcheck > 0) THEN
          ALLOCATE(tconfig(i_Bloc)%icheck(idimcheck),STAT=iretalloc)
          IF (iretalloc /=0) CALL Abor1("** ERROR : ReadBufrConfig() can't allocate tconfig%icheck(:)")
          tconfig(i_Bloc)%icheck(:) = -1
        ENDIF
        IF (idimoffset > 0) THEN 
          ALLOCATE(tconfig(i_Bloc)%ioffset(idimoffset),STAT=iretalloc)
          IF (iretalloc /=0) CALL Abor1("** ERROR : ReadBufrConfig() can't allocate tconfig%ioffset(:)")
          tconfig(i_Bloc)%ioffset(:) = -1
        ENDIF
        IF (idimtab > 0) THEN 
          ALLOCATE(itab(idimtab,2),STAT=iretalloc)
          IF (iretalloc /=0) CALL Abor1("** ERROR : ReadBufrConfig() can't allocate itab(:,:)")
          itab(:,:) = -1
        ENDIF
        IF (iretalloc /=0) CALL Abor1("** ERROR : ReadBufrConfig() can't allocate tconfig%ictrlcodage(:)")

        ictrlnbctrl                   = 0
        ictrlnbval                    = 0
        ictrlnbcheck                  = 0
        ictrlnboffset                 = 0
        idimindice                    = 0
        tconfig(i_Bloc)%ssensor(1:16) = csensor(1:16)
      
        DO i=1,(idimctrlcodage+idimcheck+idimoffset+idimtab)
          READ(iunitficfg,FMT='(a255)',IOSTAT=iret) crecord
          IF (iret /=0 .OR. crecord(1:3) == 'END' .OR. crecord(1:5) == '/BUFR') THEN
            WRITE(cl_error,'("** ERROR : ReadBufrConfig() description block incorrect for ",I3)') i_Bloc
            CALL Abor1(TRIM(cl_error))
          ENDIF
          READ(crecord,*) cquoi,ind1,ind2
          SELECT CASE (TRIM(ADJUSTL(cquoi)))
          CASE ('codage')
            ictrlnbctrl = ictrlnbctrl + 1
            IF (ictrlnbctrl > idimctrlcodage) THEN
              WRITE(cl_error,'("** ERROR :  ReadBufrConfig() nombre de codages incorrect pour ",I3)') i_Bloc
              CALL Abor1(TRIM(cl_error))
            ENDIF
            tconfig(i_Bloc)%ictrlcodage(ind1) = ind2
          CASE ('control')
            ictrlnbcheck = ictrlnbcheck + 1
            IF (ind1 > idimcheck) THEN
              WRITE(cl_error,'("** ERROR :  ReadBufrConfig() nombre de controles incorrect pour ",I3)') i_Bloc
              CALL Abor1(TRIM(cl_error))
            ENDIF
            tconfig(i_Bloc)%icheck(ind1) = ind2
          CASE ('offset')
            ictrlnboffset = ictrlnboffset + 1
            IF (ind1 > idimoffset) THEN
              WRITE(cl_error,'("** ERROR :  ReadBufrConfig() nombre d''offsets incorrect pour ",I3)') i_Bloc
              CALL Abor1(TRIM(cl_error))
            ENDIF
            tconfig(i_Bloc)%ioffset(ind1) = ind2
          CASE ('values')
            ictrlnbval = ictrlnbval + 1
            IF (ictrlnbval > idimtab) THEN
              WRITE(cl_error,'("** ERROR :  ReadBufrConfig() nombre de values incorrect pour ",I3)') i_Bloc
              CALL Abor1(TRIM(cl_error))
            ENDIF
            idimindice = MAX(idimindice,ind2)
            itab(ictrlnbval,1:2) = (/ind1,ind2/)
          CASE DEFAULT
            WRITE(cl_error,'("** ERROR : ReadBufrConfig() unknown key in description block for ",I3)') i_Bloc
            CALL Abor1(TRIM(cl_error))
          END SELECT
        ENDDO
        READ(iunitficfg,FMT='(a255)',IOSTAT=iret) crecord
        IF (iret >0 .OR. (crecord(1:3) /= 'END' .AND. crecord(1:5) /= '/BUFR')) THEN
          WRITE(cl_error,'("** ERROR : ReadBufrConfig() description block incorrect for ",I3)') i_Bloc
          CALL Abor1(TRIM(cl_error))
        ENDIF
        IF (ictrlnbctrl /= idimctrlcodage .OR. ictrlnbcheck /= idimcheck .OR. &
           & ictrlnboffset /= idimoffset .OR. ictrlnbval /= idimtab) THEN
          WRITE(cl_error,'("** ERROR : ReadBufrConfig() description block incorrect for ",I3)') i_Bloc
          CALL Abor1(TRIM(cl_error))
        ENDIF
        ALLOCATE(tconfig(i_Bloc)%iindice(idimindice),STAT=iretalloc)
        IF (iretalloc /=0) CALL Abor1('** ERROR : ReadBufrConfig() cannot allocate memory for tconfig%iindice(:)')
        tconfig(i_Bloc)%iindice(:) = -1
        DO i=1, ictrlnbval
          tconfig(i_Bloc)%iindice(itab(i,2)) = itab(i,1)
        ENDDO
        IF (ALLOCATED(itab)) DEALLOCATE(itab)
      ENDIF
    ENDDO
    
    CLOSE(iunitficfg)
    WRITE(batout,'("*** INFO - BATOR : template BUFR prevus = ",I3,", lus = ",i3)') INbTypeBufr, i_Bloc
    INbTypeBufr = i_Bloc
    WRITE(batout,'("*** INFO - BATOR : Lecture de param.cfg pour BUFR OK.")')

  IF (lhook) CALL Dr_Hook('ReadBufrConfig',1,zhook_handle)

END SUBROUTINE ReadBufrConfig

!**************************************************************************************************
! Subroutine/Function | ReadGpssolWhiteList
! Source Filename     | bator_lecture_mod.F90
! Author              | F. Guillaume (CNRM/GMAP/OBS)
! Creation Date       | 08/07/2011
!--------------------------------------------------------------------------------------------------
! Description : read White list for Gpssol data (list.gpssol)
!               
!--------------------------------------------------------------------------------------------------
! Global Variables : TS_Gpssol (bator_module.F90)
!                    INbAllowedGpssol (bator_module.F90 - can be previously initialized via namelist)
!                    inbslot
!                    it_date_slot
!                    CenterSlots
!--------------------------------------------------------------------------------------------------
! History :
!           14/12/2011 Guillaume F. : dynamic allocation of TS_Gpssol (override INbAllowedGpssol)
!**************************************************************************************************
SUBROUTINE ReadGpssolWhiteList(INbAllowedGpssol,TS_Gpssol,GpssolMethod)

  TYPE(T_Gpssol),DIMENSION(:),POINTER           :: TS_Gpssol
  INTEGER(KIND=jpim),INTENT(INOUT)              :: INbAllowedGpssol
  INTEGER(KIND=jpim),PARAMETER                  :: iunitficfg = 15
  INTEGER(KIND=jpim)                            :: iret, iretalloc
  INTEGER(KIND=jpim)                            :: i
  TYPE(T_Gpssol)                                :: TS_tampon
  REAL(KIND=jprd)                               :: zhook_handle
  CHARACTER(LEN=256)                            :: cl_error
  CHARACTER(LEN=4),INTENT(IN)                   :: GpssolMethod

  IF (lhook) CALL Dr_Hook('ReadGpssolWhiteList',0,zhook_handle)

  i = 0
  OPEN(iunitficfg,FILE='list_gpssol',ACTION='read',FORM='formatted',STATUS='old',IOSTAT=iret)
  IF (iret /= 0) CALL abor1("** ERROR : ReadGpssolWhiteList() can't find list_gpssol file")

  DO WHILE (iret == 0)
    READ(iunitficfg,*,IOSTAT=iret) TS_tampon%WhiteList%statid, TS_tampon%WhiteList%lat, TS_tampon%WhiteList%lon,&
                                 & TS_tampon%WhiteList%alt, TS_tampon%WhiteList%dt, TS_tampon%WhiteList%bias,&
                                 & TS_tampon%WhiteList%future_use, TS_tampon%WhiteList%obserr
    i = i + 1
  ENDDO

  REWIND(iunitficfg)
  INbAllowedGpssol = i - 1
  ALLOCATE(TS_Gpssol(INbAllowedGpssol),STAT=iretalloc)
  IF (iretalloc /=0) CALL Abor1("** ERROR : bator_initloc can't allocate TS_Gpssol(:)")

  iret = 0
  i    = 0 

  DO WHILE (iret == 0 .AND. i < INbAllowedGpssol)
    i = i + 1
    READ(iunitficfg,*,IOSTAT=iret) TS_Gpssol(i)%WhiteList%statid, TS_Gpssol(i)%WhiteList%lat, TS_Gpssol(i)%WhiteList%lon,&
                                 & TS_Gpssol(i)%WhiteList%alt, TS_Gpssol(i)%WhiteList%dt, TS_Gpssol(i)%WhiteList%bias,&
                                 & TS_Gpssol(i)%WhiteList%future_use, TS_Gpssol(i)%WhiteList%obserr
    SELECT CASE (iret)
    CASE (:-1)
      i = i - 1
    CASE (1:)
      WRITE(cl_error,'("** ERROR : ReadGpssolWhiteList() ",I3," description block is incorrect.")') i
      CALL Abor1(TRIM(cl_error))
    CASE DEFAULT
      IF (LEN_TRIM(TS_Gpssol(i)%WhiteList%statid) /= 8) i = i - 1
      IF (TS_Gpssol(i)%WhiteList%bias < -1.e6 .OR. TS_Gpssol(i)%WhiteList%bias > 1.e6) TS_Gpssol(i)%WhiteList%bias = 0.
      IF (LVARBC_APD) TS_Gpssol(i)%WhiteList%bias = 0.
      ALLOCATE(TS_Gpssol(i)%SlotList(inbslot),STAT=iretalloc)
      IF (iretalloc /= 0) CALL Abor1("** ERROR : ReadGpssolWhiteList() can't allocate TS_Gpssol(:)%SlotList")
    END SELECT
  ENDDO
  CLOSE(iunitficfg)
  WRITE(batout, '("*** INFO - BATOR : Waited gpssol = ",I5)') INbAllowedGpssol
  INbAllowedGpssol = i
  WRITE(batout,'("*** INFO - BATOR : list_gpssol reading OK.")')
  IF (ANY(GpssolMethod == (/'CENT','MEAN'/))) THEN 
    WRITE(batout,'("*** INFO - BATOR : Selection Method activated -> ",A4)') GpssolMethod
  ELSE
    WRITE(batout,'("** WARNING : Selection Method unknown !")')
  ENDIF

  IF (lhook) CALL Dr_Hook('ReadGpssolWhiteList',1,zhook_handle)

END SUBROUTINE ReadGpssolWhiteList

END MODULE BATOR_LECTURES_MOD
!=============================================================
