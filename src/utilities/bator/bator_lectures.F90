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

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE
implicit none
INTEGER(KIND=JPIM), INTENT(IN) :: kfic              
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs, kw
INTEGER(KIND=JPIM) :: j,jobs ,jw ,ival , iw, ii, isup, ilw, ilnsup, kw0
INTEGER(KIND=JPIM) :: iret, ierr, itdate(6)
REAL(KIND=JPRB), allocatable :: ztempo(:,:) 
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(len=15) :: nomfic

! - 1 - initialisations
!--------------------------------------
IF (LHOOK) CALL DR_HOOK('BATOR_LECOBSOUL',0,ZHOOK_HANDLE)
if (TREF_FICOBS(kfic)%nomfic /= '') then
  write(nomfic,'(''OBSOUL.'',a8)') TREF_FICOBS(kfic)%nomfic
else
  nomfic='OBSOUL'
endif

! - 2 - initialisations
!--------------------------
allocate ( ztempo (JPNBWM,TREF_FICOBS(kfic)%ilwag) )
ilw=TREF_FICOBS(kfic)%ilwag
ilnsup=TREF_FICOBS(kfic)%ilsup
kw0=kw
ierr=0

! - 3 - ouverture du fichier issu de l'extraction
!       lectures initiales
!-------------------------------------------------------------
open (NULOBI,FILE=nomfic,FORM='FORMATTED',STATUS='OLD',ERR=901)
 
read (NULOBI,*,ERR=902) ival,ival

! lecture   format obsoul historique sans bloc 200 
!--------------------------------------------------
if ( ilnsup == 0 )  then    
  write(NULOUT,*) 'Lecture historique - sans bloc 200'
  do jobs=1,TREF_FICOBS(kfic)%nbobs
    read (NULOBI,*,ERR=902,END=100) &
      & ZENT(kobs+1,NCIRLN),ZENT(kobs+1,NCIOTP),ZENT(kobs+1,NCIOCH), &
      & ZENT(kobs+1,NCILAT),ZENT(kobs+1,NCILON),CLSID(kobs+1),       &
      & ZENT(kobs+1,NCIDAT),ZENT(kobs+1,NCIETM),ZENT(kobs+1,NCIALT), &
      & ZENT(kobs+1,NCINLV),ZENT(kobs+1,NCIRFL),ZENT(kobs+1,NCISTD), &
      & ((ztempo(jw,j),j=1,ilw),jw=1,int(ZENT(kobs+1,NCINLV)))
    call bator_formdate(int(ZENT(kobs+1,NCIDAT)),int(ZENT(kobs+1,NCIETM)),itdate)
    call bator_verifdate(itdate,iret)
    if (iret == 1) then
      ierr=ierr+1 ;cycle
    endif
    do jw=1,int(ZENT(kobs+1,NCINLV))
      ZWAGON (kw+jw,1:ilw)=ztempo(jw,1:ilw)
    enddo
    kw=kw+int(ZENT(kobs+1,NCINLV))
    if (kw-kw0 > TREF_FICOBS(kfic)%nbwag) go to 903
    kobs=kobs+1
  enddo

! lecture   format obsoul historique avec bloc 200 
!----------------------------------------------------
else if ( ilnsup == -999 ) then
  write(NULOUT,*) 'Lecture historique - avec bloc 200 en nombre variable'
  do jobs=1,TREF_FICOBS(kfic)%nbobs
    read (NULOBI,*,ERR=902,END=100) &
      & ZENT(kobs+1,NCIRLN),ZENT(kobs+1,NCIOTP),ZENT(kobs+1,NCIOCH), &
      & ZENT(kobs+1,NCILAT),ZENT(kobs+1,NCILON),CLSID(kobs+1),       &
      & ZENT(kobs+1,NCIDAT),ZENT(kobs+1,NCIETM),ZENT(kobs+1,NCIALT), &
      & ZENT(kobs+1,NCINLV),ZENT(kobs+1,NCIRFL),ZENT(kobs+1,NCISTD), &
      & ((ztempo(jw,j),j=1,ilw),jw=1,int(ZENT(kobs+1,NCINLV)))
    ii=0
    call bator_formdate(int(ZENT(kobs+1,NCIDAT)),int(ZENT(kobs+1,NCIETM)),itdate)
    call bator_verifdate(itdate,iret)
    if (iret == 1) then
      ierr=ierr+1 ;cycle
    endif
    do jw=1,int(ZENT(kobs+1,NCINLV))
      if (ztempo(jw,1) == 200) then
        do j=2,ilw
          ii=ii+1
          ZENTSUP(kobs+1,ii) = ztempo(jw,j)
        enddo
        ZENT(kobs+1,NCINLV)=ZENT(kobs+1,NCINLV)-1
      else
        kw=kw+1
        ZWAGON (kw,1:ilw)=ztempo(jw,1:ilw)
      endif
    enddo
    if (kw-kw0 > TREF_FICOBS(kfic)%nbwag ) go to 903
    kobs=kobs+1
  enddo

! lecture   format obsoul historique avec bloc 200 - fixe
!---------------------------------------------------------
else if ( ilnsup < 0 ) then
  write(NULOUT,*) 'Lecture historique - avec bloc 200 en nombre fixe'
  do jobs=1,TREF_FICOBS(kfic)%nbobs
    read (NULOBI,*,ERR=902,END=100) &
      & ZENT(kobs+1,NCIRLN),ZENT(kobs+1,NCIOTP),ZENT(kobs+1,NCIOCH), &
      & ZENT(kobs+1,NCILAT),ZENT(kobs+1,NCILON),CLSID(kobs+1),       &
      & ZENT(kobs+1,NCIDAT),ZENT(kobs+1,NCIETM),ZENT(kobs+1,NCIALT), &
      & ZENT(kobs+1,NCINLV),ZENT(kobs+1,NCIRFL),ZENT(kobs+1,NCISTD), &
      & ((ztempo(jw,j),j=1,ilw),jw=1,int(ZENT(kobs+1,NCINLV)))
    call bator_formdate(int(ZENT(kobs+1,NCIDAT)),int(ZENT(kobs+1,NCIETM)),itdate)
    call bator_verifdate(itdate,iret)
    if (iret == 1) then
      ierr=ierr+1 ;cycle
    endif
    do j=1,iabs(ilnsup)
      iw = ((j-1)/(ilw-1))+1
      ii = ((ilw-1)*(1-iw))+1
      ZENTSUP(kobs+1,j) = ztempo(iw,j+ii)
    enddo
    isup = ((iabs(ilnsup)-1)/(ilw-1)) + 1
    ZENT(kobs+1,NCINLV)=ZENT(kobs+1,NCINLV)-isup
    do jw=1,int(ZENT(kobs+1,NCINLV))
      ZWAGON (kw+jw,1:ilw)=ztempo(jw+isup,1:ilw)
    enddo
    kw=kw+int(ZENT(kobs+1,NCINLV))
    if (kw-kw0 > TREF_FICOBS(kfic)%nbwag) go to 903
    kobs=kobs+1
  enddo

! lecture    format obsoul 1 bloc 200 taille variable
!-------------------------------------------------------
else
  write(NULOUT,*) 'Lecture historique - 1 bloc 200 de taille variable'
  do jobs=1,TREF_FICOBS(kfic)%nbobs
    read (NULOBI,*,ERR=902,END=100) &
      & ZENT(kobs+1,NCIRLN),ZENT(kobs+1,NCIOTP),ZENT(kobs+1,NCIOCH), &
      & ZENT(kobs+1,NCILAT),ZENT(kobs+1,NCILON),CLSID(kobs+1),       &
      & ZENT(kobs+1,NCIDAT),ZENT(kobs+1,NCIETM),ZENT(kobs+1,NCIALT), &
      & ZENT(kobs+1,NCINLV),ZENT(kobs+1,NCIRFL),ZENT(kobs+1,NCISTD), &
      & (ZENTSUP(kobs+1,j),j=1,ilnsup+1),                        &
      & ((ZWAGON(kw+jw,j),j=1,ilw),jw=1,int(ZENT(kobs+1,NCINLV)))
    call bator_formdate(int(ZENT(kobs+1,NCIDAT)),int(ZENT(kobs+1,NCIETM)),itdate)
    call bator_verifdate(itdate,iret)
    if (iret == 1) then
      ierr=ierr+1 ;cycle
    endif
    kw=kw+int(ZENT(kobs+1,NCINLV))
    if (kw-kw0 > TREF_FICOBS(kfic)%nbwag) go to 903
    kobs=kobs+1
  enddo
endif

read (NULOBI,*,END=200) ztempo(1,1)
  write(NULOUT,*) 'WARNING : incoherence nbobs sur refdata : ', TREF_FICOBS(kfic)%format, &
    & '-',TREF_FICOBS(kfic)%nomfic
200 continue

! arret lecture sur fin de fichier
100 continue
if ( TREF_FICOBS(kfic)%nbobs /= jobs-1 ) then
  write(NULOUT,*) 'WARNING : incoherence nbobs sur refdata : ', TREF_FICOBS(kfic)%format, &
    & '-',TREF_FICOBS(kfic)%nomfic
  TREF_FICOBS(kfic)%nbobs = jobs-1
endif

if (ierr > 0) write(NULOUT,'(a27,i8)') 'WARNING - date incorrecte :',ierr

close(NULOBI)
deallocate ( ztempo )

IF (LHOOK) CALL DR_HOOK('BATOR_LECOBSOUL',1,ZHOOK_HANDLE)
RETURN

!---------- Gestion des erreurs -------------------------------
901  continue
write(NULOUT,*) 'ERR : bator_lecobsoul : erreur ouverture ', nomfic
STOP 1

902  continue
write(NULOUT,*) 'ERR : bator_lecobsoul : erreur lecture OBSOUL ',jobs
STOP 1

903  continue
write(NULOUT,*) 'ERR : bator_lecobsoul : nb wagon > valeur refdata '
call flush(NULOUT)
STOP 1

END SUBROUTINE bator_lecobsoul

!===============================================================================

SUBROUTINE bator_lecobsoul0(kfic)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!  Objet : lecture preliminaire  
!  Valeur modifiee : INBOBS, INBWAG
!  arguments : klw = longueur d'un wagon = 5 si pas de refdata
!              klnsup = longueur entete complementaire 
!                    <0 -> ancien format (200 x x x x)*klnsup
!                          nouveau 200 x x x   (nb x = klnsup)
!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCOCTP, ONLY : NSATOB, NGTHRB, NSCATT, NSTB87, NSSMI
USE BATOR_MODULE

implicit none
INTEGER(KIND=JPIM), INTENT(IN) :: kfic
INTEGER(KIND=JPIM) :: ival, inbw, ilw, j, iotp, ioch, icodmes, itb(0:3)
INTEGER(KIND=JPIM) :: ilnsup
CHARACTER(len=8) :: cval
CHARACTER(len=15) :: nomfic
REAL(KIND=JPRB) :: zval
REAL(KIND=JPRB), allocatable :: ztval(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! - 1 - ouverture du fichier issu de l'extraction
!       lecture initiale pour determiner le nb de donnees
!-------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BATOR_LECOBSOUL0',0,ZHOOK_HANDLE)

if (TREF_FICOBS(kfic)%nomfic /= '') then
  write(nomfic,'(''OBSOUL.'',a8)') TREF_FICOBS(kfic)%nomfic
else
  nomfic='OBSOUL'
endif
if ( TREF_FICOBS(kfic)%nbobs > 0 ) then  ! lecture initiale pas indispensable

  write(NULOUT,*) 'Pas de lecture initiale '
  INBOBS = INBOBS + TREF_FICOBS(kfic)%nbobs
  INBWAG = INBWAG + TREF_FICOBS(kfic)%nbwag

else  ! lecture initiale

  TREF_FICOBS(kfic)%nbobs=0
  TREF_FICOBS(kfic)%nbwag=0
  itb(:)=0
  ilw=TREF_FICOBS(kfic)%ilwag
  allocate ( ztval(ilw) )
  open (NULOBI,FILE=nomfic,FORM='FORMATTED',STATUS='OLD',ERR=901)
  read (NULOBI,*,ERR=902,END=200) ival,ival
100 continue
  read (NULOBI,*,ERR=902,END=200) &
   & ival,iotp,ioch,zval,zval,cval,ival,ival,zval,inbw,ival,ival, &
   & (ztval(:),j=1,inbw)  
  TREF_FICOBS(kfic)%nbwag=TREF_FICOBS(kfic)%nbwag+inbw
  TREF_FICOBS(kfic)%nbobs=TREF_FICOBS(kfic)%nbobs+1
  icodmes = mod(ioch,1000)
  if (icodmes == NGTHRB) then
    inbw=inbw-3 ; itb(3)=1
  elseif ((iotp == NSATOB).and.(icodmes == NSTB87)) then
    inbw=inbw-1 ; itb(1)=1
  elseif (iotp == NSCATT) then
    inbw=inbw-1 ; itb(1)=1
  elseif (icodmes == NSSMI) then
    inbw=inbw-2 ; itb(2)=1
  else
    itb(0)=1
  endif
  go to 100
200 continue
  deallocate ( ztval )
  if ( sum(itb(:)) > 1 ) then
    ilnsup = -999
  else
    ilnsup = 0
    do j=1,3
      ilnsup = max(ilnsup,itb(j)*j)
    enddo
    ilnsup = ilnsup*(5-1)*(-1)
  endif
  TREF_FICOBS(kfic)%ilsup=ilnsup
  INBWAG = INBWAG + TREF_FICOBS(kfic)%nbwag
  INBOBS = INBOBS + TREF_FICOBS(kfic)%nbobs

endif
write(NULOUT,601) nomfic,TREF_FICOBS(kfic)%nbobs, &
 & TREF_FICOBS(kfic)%nbwag

close(NULOBI)

IF (LHOOK) CALL DR_HOOK('BATOR_LECOBSOUL0',1,ZHOOK_HANDLE)
RETURN

! ----- formats
601 format(/,'fichier ',a15,' : INBOBS = ',i8,' INBWAG = ',i8)

!---------- Gestion des erreurs -------------------------------
901  continue
write(NULOUT,*) 'ERR : bator_lecobsoul0 : erreur ouverture ', nomfic
STOP 1

902  continue
write(NULOUT,*) 'ERR : bator_lecobsoul0 : erreur lecture OBSOUL ',INBOBS
STOP 1

END SUBROUTINE bator_lecobsoul0

!===============================================================================

SUBROUTINE bator_lecbufr(kfic,kobs,kw)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/OBS    06/2004
!  Objet : appel du programme de decodage ad-hoc
!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE
USE bufr_module

implicit none
INTEGER(KIND=JPIM), INTENT(IN) :: kfic    
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs,kw
INTEGER(KIND=JPIM)                :: nobs,nelev
CHARACTER(len=13) nomfic
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LECBUFR',0,ZHOOK_HANDLE)

! decodage du buffer
!---------------------
write(nomfic,'(''BUFR.'',a8)') TREF_FICOBS(kfic)%nomfic
select case (TREF_FICOBS(kfic)%type)
case ('airs')
  call bator_lbufr_airs(nomfic,kobs,kw)
case ('aqua')
  if (trim(nomfic)=='BUFR.airsbt') then
    call bator_lbufr_airs_amsua(nomfic,kobs,kw)
  else
    call bator_lbufr_aqua(nomfic,kobs,kw)
  endif
case ('amsua')
  call bator_lbufr_amsua(nomfic,kobs,kw)
case ('amsub')
  call bator_lbufr_amsub(nomfic,kobs,kw)
case ('hirs')
  call bator_lbufr_hirs(nomfic,kobs,kw)
case ('ascat')
  call bator_lbufr_ascat(nomfic,kobs,kw)
case ('ersuwi')
  call bator_lbufr_ersuwi(nomfic,kobs,kw)
case ('geowind')
  call bator_lbufr_geowind(nomfic,kobs,kw)
case ('sev')
  call bator_lbufr_sev(nomfic,kobs,kw)
case ('qscat')
  call bator_lbufr_qscat(nomfic,kobs,kw)
case ('gpsro')
  call bator_lbufr_gpsro(nomfic,kobs,kw)
case ('ssmi')
  call bator_lbufr_ssmi(nomfic,kobs,kw)
case ('radarv')
  nobs = TREF_FICOBS(kfic)%coobs
  nelev = TREF_FICOBS(kfic)%nbsubset
  call bator_lbufr_radar(nomfic,kobs,kw,nobs,nelev)
case default
  write(NULOUT,701) TREF_FICOBS(kfic)%type
  stop 1
end select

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

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE
USE bufr_module

implicit none
INTEGER(KIND=JPIM), INTENT(IN) :: kfic
INTEGER(KIND=JPIM) :: iret, iword, inbloc, nbw, inbsup
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(len=13) :: nomfic  

IF (LHOOK) CALL DR_HOOK('BATOR_LECBUFR0',0,ZHOOK_HANDLE)
 
! lecture du bufr
!----------------------------------
  inbloc=0
  iret=0
  write(nomfic,'(''BUFR.'',a8)') TREF_FICOBS(kfic)%nomfic
  call pbopen(NULOBI,trim(nomfic),'r',iret)
  if (iret /= 0) then
    write(NULOUT,801); STOP 1
  endif
  iret=0
100 continue
  call pbbufr(NULOBI,kbuff,jbyte,kbufl,iret)
  if(iret == -1) go to 200
  if(iret < -1) then
    write(NULOUT,802); STOP 1
  endif
  iret=0
  iword=kbufl/(jbpw/8)+1
  call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,iret)
  if (iret /= 0) then
    write(NULOUT,803); STOP 1
  endif
  iret=0
  inbloc=inbloc+ksup(6)
  go to 100
200 continue
  call pbclose(NULOBI,iret)

  if(TREF_FICOBS(kfic)%nbwag < 0) then
    write(NULOUT,701) TREF_FICOBS(kfic)%type
    stop 1
  endif
  TREF_FICOBS(kfic)%nbsubset = inbloc
  inbloc=inbloc*TREF_FICOBS(kfic)%coobs
  INBOBS=INBOBS+inbloc
  INBWAG=INBWAG+inbloc*TREF_FICOBS(kfic)%nbwag
  write(NULOUT,601) nomfic,inbloc,inbloc*TREF_FICOBS(kfic)%nbwag

IF (LHOOK) CALL DR_HOOK('BATOR_LECBUFR0',1,ZHOOK_HANDLE)
RETURN

! formats
!---------------------------------
601 format(/,'fichier ',a15,' : INBOBS = ',i8,' INBWAG = ',i8)
701 format(/,'ERR : type bufr inconnu   cf refdata : ',a8,/)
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

USE PARKIND1  ,ONLY : JPRB, JPIM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE

implicit none
INTEGER(KIND=JPIM), INTENT(IN) :: kfic
INTEGER(KIND=JPIM), INTENT(INOUT) :: kobs,kw
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LECGRIB',0,ZHOOK_HANDLE)
 
! decodage du buffer
!---------------------
select case (TREF_FICOBS(kfic)%type)
case ('sev')
  call bator_lgrib_sev(kobs,kw)
case ('sevb')
  call bator_lgrib_sevb(kobs,kw)
case default
  write(NULOUT,701) TREF_FICOBS(kfic)%type
  stop 1
end select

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

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE

implicit none
INTEGER(KIND=JPIM), INTENT(IN) :: kfic
INTEGER(KIND=JPIM) :: iret, nbw, inbsup, i1, nb1, i2, nb2, inbsaut, inbloc
CHARACTER(LEN=12) :: cgrid
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LECGRIB0',0,ZHOOK_HANDLE)

inbsaut=1

if(TREF_FICOBS(kfic)%nbwag < 0) then
  write(NULOUT,701) TREF_FICOBS(kfic)%type
  stop 1
endif
select case (TREF_FICOBS(kfic)%type)
case ('sev')
  cgrid = 'SPACEMS08'
  i1=2 ; i2=3 ; inbsaut=NFREQ_SEV

  call rgb_init(iret)
  if (iret < 0) then
    write(NULOUT,801) iret; STOP 1
  endif
  call rgb_getparam(cgrid,i1,nb1,iret)
    nb1=int(nb1/inbsaut)
  if (iret < 0) then
    write(NULOUT,802) iret,i1; STOP 1
  endif
  call rgb_getparam(cgrid,i2,nb2,iret)
  nb2=int(nb2/inbsaut)
  if (iret < 0) then
    write(NULOUT,803) iret,i2; STOP 1
  endif
case ('sevb')
  cgrid = 'GRIBEX read'
  nb1=NLON_GRIB/NFREQ_SEV
  nb2=NLAT_GRIB/NFREQ_SEV
end select
 
inbloc=nb1*nb2*TREF_FICOBS(kfic)%coobs
INBOBS=INBOBS+inbloc
INBWAG=INBWAG+inbloc*TREF_FICOBS(kfic)%nbwag
write(NULOUT,601) cgrid,inbloc,inbloc*TREF_FICOBS(kfic)%nbwag

IF (LHOOK) CALL DR_HOOK('BATOR_LECBUFR',1,ZHOOK_HANDLE)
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

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE

implicit none
INTEGER(KIND=JPIM) :: ivg, j, il
character :: chaine*180
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LECLNDIAP',0,ZHOOK_HANDLE)
INBLNDIAP(:)=0
LN_DIAP(:)%iaction=0 ! blacklistage
LN_DIAP(:)%code=''
LN_DIAP(:)%cident=''
do j=1,20
  LN_DIAP(:)%vref(j)=-1
enddo
il=0

! - 1 - ouverture/lecture du fichier LISTE_NOIRE_DIAP
!-------------------------------------------------------------
open (NULFLN,FILE='LISTE_NOIRE_DIAP',FORM='FORMATTED',STATUS='OLD',IOSTAT=ivg)
 
if ( ivg /= 0 ) then
  write (NULOUT,801) ivg
else
  do
    il=il+1
    2     continue
    read (NULFLN,FMT=100,ERR=2,END=1)    &
     & LN_DIAP(il)%iotp,                 &! type d'observation (NCMOTP)
     & LN_DIAP(il)%icodmes,              &! code message (NCMOCH)
     & LN_DIAP(il)%ivarno,               &! numero de variable (NCMVNM)
     & LN_DIAP(il)%cident,               &! indicatif 
     & chaine  
    INBLNDIAP(LN_DIAP(il)%iotp) = INBLNDIAP(LN_DIAP(il)%iotp) + 1
    if ((chaine(1:1) /= '').and.(chaine(1:1) /= '!')) &
     & call bator_leclnchaine(chaine,il,0)  
  enddo
endif
1 continue
close (NULFLN)

IF (LHOOK) CALL DR_HOOK('BATOR_LECLNDIAP',1,ZHOOK_HANDLE)
RETURN

!---------- Formats -------------------------------------------
100 format(i2,1x,10x,1x,i3,1x,i3,1x,a8,1x,8x,1x,180a)
801 format(//,' Warning : Ouverture LISTE_NOIRE_DIAP impossible :  ' &
 & 'Code : ',I13,//)  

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

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE
implicit none

character :: chaine*180, cc*1, cvarno*3
INTEGER(KIND=JPIM) :: il,in,ivg,j
REAL(KIND=JPRB) :: ZHOOK_HANDLE
 
IF (LHOOK) CALL DR_HOOK('BATOR_LECLLOC',0,ZHOOK_HANDLE)
LELIM=.false.
LN_LOC(:)%code=''
LN_LOC(:)%cident=''
LN_LOC(:)%ivarno=-999
do j=1,20
  LN_LOC(:)%vref(j)=0
enddo
il=0
open (NULFLN,FILE='LISTE_LOC',FORM='FORMATTED',STATUS='OLD',IOSTAT=ivg)

if ( ivg /= 0 ) then
  write (NULOUT,801) 
else
  do in=1,5
    read (NULFLN,*) 
  enddo
  ligne : do  ! lecture du fichier
    il=il+1
! lecture des donnees obligatoires
!------------------------------------
    read (NULFLN,'(a1,i3,i4,a9,i4,1x,a3,1x,180a)',IOSTAT=ivg,END=1) cc,           &
     & LN_LOC(il)%iotp,LN_LOC(il)%icodmes,LN_LOC(il)%cident,LN_LOC(il)%iprod, &
     & cvarno, chaine  
     if ( cvarno /= '   ') read(cvarno,'(i3)') LN_LOC(il)%ivarno
    if ( ivg > 0 ) then
      write (NULOUT,802) ivg
      stop 2
    endif
! lecture des donnees facultatives
!----------------------------------------------
    select case (cc)
      case ('N')  ; LN_LOC(il)%iaction=0   ! blacklist
      case ('E')  
        LN_LOC(il)%iaction=-1  ! elimination
        LELIM = .true.
      case ('O')  ; LN_LOC(il)%iaction=1   ! forcage
    end select
    if ((chaine(1:1) /= '').and.(chaine(1:1) /= '!')) &
     & call bator_leclnchaine(chaine,il,1)  
  enddo ligne
endif
1 continue
close(NULFLN)
INBLNLOC=il-1

IF (LHOOK) CALL DR_HOOK('BATOR_LECLLOC',1,ZHOOK_HANDLE)
RETURN

!---------- Formats -------------------------------------------
801 format(//,' Warning : pas de fichier LISTE_LOC ',//)
802 format(//,' ERR : pb de format sur LISTE_LOC ',i10,//)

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

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE

implicit none

character :: chaine*180
INTEGER(KIND=JPIM) :: kl,ktype
INTEGER(KIND=JPIM) :: i0,in,ireso,iheure, inbcode
TYPE(TAB_LN) :: YL_TAB_LOC(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
 
IF (LHOOK) CALL DR_HOOK('BATOR_LECLNCHAINE',0,ZHOOK_HANDLE)
if (ktype == 0) then
  YL_TAB_LOC(1)=LN_DIAP(kl)
else
  YL_TAB_LOC(1)=LN_LOC(kl)
endif
i0=1
if ( chaine(1:1) /= 'H' ) then
  YL_TAB_LOC(1)%code=chaine(1:4)
  read(chaine(5:5),'(i1)') inbcode
  if (YL_TAB_LOC(1)%code /= 'PROF') then
    do in=1,inbcode
      i0=6+(in-1)*8
      read(chaine(i0:i0+8),*) YL_TAB_LOC(1)%vref(in)
    enddo
    i0=6+inbcode*8 + 2
  else
    YL_TAB_LOC(1)%vref(1)=inbcode
    do in=1,inbcode
      i0=6+(in-1)*8
      read(chaine(i0:i0+8),*) YL_TAB_LOC(1)%vref(in+1)
    enddo
    do in=1,inbcode+1
      i0=6+(inbcode)*8+(in-1)*2
      read(chaine(i0:i0+1),*) YL_TAB_LOC(1)%vref(in+inbcode+1)
    enddo
    i0=6+inbcode*8+(inbcode+1)*2 + 2
  endif
  if (ktype == 0) then
    LN_DIAP(kl)=YL_TAB_LOC(1)
  else
    LN_LOC(kl)=YL_TAB_LOC(1)
  endif
endif

if ((chaine(i0:i0) == ' ').or.(chaine(i0:i0) == '!')) then
   if(LHOOK) CALL DR_HOOK('BATOR_LECLNCHAINE',1,ZHOOK_HANDLE)
   RETURN
endif

if (chaine(i0:i0) /= 'H') then
  write(NULOUT,*) 'Attention : revoir ecriture LISTE_LOC'
  IF (LHOOK) CALL DR_HOOK('BATOR_LECLNCHAINE',1,ZHOOK_HANDLE)
  RETURN
endif
ireso=1
do while (chaine(i0:i0) == 'H')
  read(chaine(i0+1:i0+2),*) iheure
  if (iheure == NRESO) ireso=0
  i0=i0+4
enddo
if (kl > 1) kl=kl-ireso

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
!    initialisations complémentaires 
!--------------------------------------------------------------------------------------
! Modifications  
!--------------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE

implicit none
INTEGER(KIND=JPIM), INTENT(OUT) :: knbfic
INTEGER(KIND=JPIM) :: j, iret, inbgrib
CHARACTER(len=256) :: cl_env
CHARACTER(len=200) :: chaine(10)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_LECREFDATA',0,ZHOOK_HANDLE)
TREF_FICOBS(:)%nomfic=""; TREF_FICOBS(:)%type=""; chaine(:)=""
knbfic=1 ; j=1 ; inbgrib=0 

open(NULOBI,FILE='refdata',FORM='FORMATTED',STATUS='OLD',IOSTAT=iret)
read(NULOBI,'(a8,1x,a8,1x,a16,1x,i8,1x,i2,1x,a200)',IOSTAT=iret) &
    & TREF_FICOBS(j)%nomfic,TREF_FICOBS(j)%format,TREF_FICOBS(j)%type, &
    & TREF_FICOBS(j)%date,TREF_FICOBS(j)%heure,chaine(j)
if (TREF_FICOBS(j)%type(1:3) == "200") then   ! test ancien format  
  rewind(NULOBI)
  read(NULOBI,'(a8,1x,a8,1x,i8,1x,i2,1x,a200)',IOSTAT=iret) &
     & TREF_FICOBS(j)%type,TREF_FICOBS(j)%format,TREF_FICOBS(j)%date, &
     & TREF_FICOBS(j)%heure,chaine(j)
  TREF_FICOBS(j)%nomfic=TREF_FICOBS(j)%type
endif
if (iret /= 0) then   ! seul cas possible = obsoul -> init implicite
  TREF_FICOBS(j)%format='OBSOUL' 
  call getenv('ODB_ANALYSIS_DATE', cl_env)
    read(cl_env(1:8),'(i8)') NDATE
  call getenv('ODB_ANALYSIS_TIME', cl_env)
    read(cl_env(1:8),'(i8)') NRESO
    NRESO=NRESO/10000
  knbfic=1
else  ! possibilite plusieurs fichiers 
  do while (iret == 0)
    j=j+1
    read(NULOBI,'(a8,1x,a8,1x,a16,1x,i8,1x,i2,1x,a200)',IOSTAT=iret) &
       & TREF_FICOBS(j)%nomfic,TREF_FICOBS(j)%format,TREF_FICOBS(j)%type, &
       & TREF_FICOBS(j)%date,TREF_FICOBS(j)%heure,chaine(j)
    if( iret == 0) then
      if ((TREF_FICOBS(j)%date /= TREF_FICOBS(1)%date).or. &
      &   (TREF_FICOBS(j)%heure /= TREF_FICOBS(1)%heure)) then
        write(NULOUT,801) j,TREF_FICOBS(j)%date,TREF_FICOBS(j)%heure
        j=j-1
      endif
    endif
  enddo
  knbfic=j-1
  NDATE=TREF_FICOBS(1)%date ; NRESO=TREF_FICOBS(1)%heure   
endif
close(NULOBI)
do j=1,knbfic
  if ( chaine(j) /= '' ) then ! nbwag = nb total de wagon 
    read (chaine(j),*) TREF_FICOBS(j)%nbobs,TREF_FICOBS(j)%nbwag, &
      & TREF_FICOBS(j)%ilwag,TREF_FICOBS(j)%ilsup
  else
    TREF_FICOBS(j)%nbobs=-999  ! nbwag = nb wagon/obs pour bufr ou grib  
    call bator_initlong(TREF_FICOBS(j)%format,TREF_FICOBS(j)%type, &
      & TREF_FICOBS(j)%coobs,TREF_FICOBS(j)%nbwag, &    ! "dim1" des tableaux Z*
      & TREF_FICOBS(j)%ilwag,TREF_FICOBS(j)%ilsup)  ! dim2 des tableaux 
  endif
  if (TREF_FICOBS(j)%format == 'GRIB') inbgrib=inbgrib+1
enddo
if (inbgrib > 1) then
  write(NULOUT,802) ; STOP 1
endif

IF (LHOOK) CALL DR_HOOK('BATOR_LECREFDATA',1,ZHOOK_HANDLE)
RETURN

! formats
!------------
801 format('ERR : lecrefdata  incoherence de date  ligne ',i2,3x,i8,'-',i2)
802 format(/,'ERR : lecrefdata  un seul fichier grib par sous-base ',/)

END SUBROUTINE bator_lecrefdata

!=============================================================
!  D. Puech   CNRM/GMAP/AAD    11/2005
!     klw = dimension ZWAGON
! 
!  elim  LAMFLAG et ZENT(jobs,15)==1  (idem zone)
!        ou lecture LISTE_LOC (E)        
!=============================================================

SUBROUTINE bator_elim(klw)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE BATOR_MODULE
USE YOMCOCTP, ONLY : NSATEM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
implicit none
#include "bator_fonction.h"

INTEGER(KIND=JPIM), INTENT(IN) :: klw
INTEGER(KIND=JPIM) :: jobs, iotp, icodmes, iprod, inlv, itlnloc(NBLLOC), inbniv
INTEGER(KIND=JPIM) :: ilnlocw, ivref, iw0, jw, iovnm, iwecr, ioecr
REAL(KIND=JPRB) :: ZENTbis(INBOBS,NCILET), ZWAGONbis(INBWAG,klw), vppp
REAL(KIND=JPRB), allocatable :: ZENTSUPbis(:,:)
character(8) :: CLSIDbis(INBOBS)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BATOR_ELIM',0,ZHOOK_HANDLE)

! - 1 - Traitement 
!---------------------------------------------------------

write(NULOUT,101)

iw0=0 ; iwecr=0 ; ioecr=0
if (lexsup) allocate ( ZENTSUPbis(INBOBS,ubound(ZENTSUP,2)) )

boucle_obs : do jobs=1,INBOBS
  iotp=int(ZENT(jobs,NCIOTP))
  icodmes = mod( int(ZENT(jobs,NCIOCH)) , 1000 )
  iprod = mod( int(ZENT(jobs,NCIOCH))/1000 , 1000 )
  inlv  = int(ZENT(jobs,NCINLV))  
  call bator_saisielnloc(iotp,icodmes,CLSID(jobs),iprod,itlnloc)

  if(iotp == NSATEM) then
    ivref = int(ZENTSUP(jobs,1))
    if (CLSID(jobs)(6:8) == '784') ivref = 11
  endif

  if ((.not.LAMFLAG).or.(int(ZENT(jobs,15)) == 1)) then   ! zone ok
    inbniv=inlv
    boucle_wagon : do jw=1,inlv
      ilnlocw=-999  
      iovnm = int(ZWAGON(iw0+jw,NCIVNM))
      if(iotp /= NSATEM) then
        ivref=iovnm
      endif
      vppp=abs( ZWAGON(iw0+jw,NCIPPP) )
      if ((iovnm /= 119).and.(iovnm /= 192)) vppp=vppp/100.
      if(sum(iabs(itlnloc(:))) /= 0) call bator_saisielnlocw(itlnloc,ivref,jobs,vppp,ilnlocw)
      if (ilnlocw == -1) then   ! elimination
        inbniv=inbniv-1 
      else ! ecriture
        iwecr=iwecr+1
        ZWAGONbis(iwecr,:)=ZWAGON(iw0+jw,:)
      endif
    enddo boucle_wagon
    if (inbniv > 0) then ! ecriture obs 
      ioecr=ioecr+1
      ZENTbis(ioecr,:)=ZENT(jobs,:)
      ZENTbis(ioecr,NCINLV)=inbniv
      if (lexsup) ZENTSUPbis(ioecr,:)=ZENTSUP(jobs,:)
      CLSIDbis(ioecr)=CLSID(jobs)
    endif
  endif
  iw0=iw0+inlv
      
enddo boucle_obs

if (ioecr > 0) then
  INBOBS=ioecr ; INBWAG=iwecr
  ZENT(1:ioecr,:)=ZENTbis(1:ioecr,:)
  if (lexsup) ZENTSUP(1:ioecr,:)=ZENTSUPbis(1:ioecr,:)
  ZWAGON(1:iwecr,:)=ZWAGONbis(1:iwecr,:)
  CLSID(1:ioecr)=CLSIDbis(1:ioecr)
  write(NULOUT,102) INBOBS,INBWAG 
else
  write(NULOUT,103) 
  INBOBS=0 ; INBWAG=0
endif

! - 2 - formats 
!---------------------------------------------------------
101     format(/,'Elimination de donnees ')
102     format(' INBOBS = ',i8,'  INBWAG = ',i12)
103     format('ERR : aucune donnee selectionnee')

IF (LHOOK) CALL DR_HOOK('BATOR_ELIM',1,ZHOOK_HANDLE)
END SUBROUTINE bator_elim

!=============================================================
