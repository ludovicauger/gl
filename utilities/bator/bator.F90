
PROGRAM bator

!------------------------------------------------------
! bator.F90   passage de l'ascii oulan au cma_odb
!
!  D. Puech   CNRM/GMAP/AAD    12/1999
!------------------------------------------------------
!  ZDATALOC : (jobs,i)
!             1 = nb de wagon apres mise a jour
!             11-21 : partie optionnelle loco
!  ITNBDATA : (nbpool,jpnotp,6)
!------------------------------------------------------
! Modifications
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        D.Puech       17/06/2004  nouvelle organisation
!------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE
USE YOMDB  
USE YOMCOCTP  , ONLY : NSCATT, NRADAR
USE PARDIMO, ONLY : JPNOTP

! - 0 -  declarations et initialisations
!--------------------------------------------
implicit none
! definitions bator
INTEGER(KIND=JPIM), allocatable :: ITNBDATA(:,:,:)
character(len=256) :: cl_env, chaine
character(len=8) :: ctype, cformat
! definitions odb
character(len=20) :: dbname 
INTEGER(KIND=JPIM) :: info(32), j, ipool, iret, iw0, ilw
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! - 0 -  initialisation des modules 
!------------------------------
IF (LHOOK) CALL DR_HOOK('BATOR',0,ZHOOK_HANDLE)
call SETCOMCM(NULOUT)       ! yomcma
call SUCMOCTP(NULOUT)       ! yomcoctp
call SUCMAD1                ! yomcmddr
call SUVNMB(NULOUT)         ! nvnumb
call SUCST(NULOUT,20000101,0,.false.) ! yomcst
call bator_initloc
iw0=0

! - 1 -  parametres d'execution
!---------------------------------
call getenv('ODB_CMA',cl_env)
  if (cl_env /= ' ') dbname = trim(cl_env)
call getenv('TO_ODB_DEBUG', cl_env)
  L_debug = (trim(cl_env) == '1')
call getenv('BATOR_NBSLOT',cl_env)
  INBSLOT=7
  if (cl_env /= ' ') read(cl_env(1:2),'(i2)') INBSLOT
call getenv('BATOR_NBPOOL',cl_env)
  INBPOOL=1
  if (cl_env /= ' ') read(cl_env(1:2),'(i2)') INBPOOL
ctype=""; chaine=""
open(NULOBI,FILE='refdata',FORM='FORMATTED',STATUS='OLD',IOSTAT=iret)
if (iret == 0) read(NULOBI,'(a8,1x,a8,1x,i8,1x,i2,1x,a200)',IOSTAT=iret) &
  &  ctype,cformat,NDATE,NRESO,chaine
if (iret /= 0) then
  cformat='OBSOUL'
  call getenv('BATOR_LECTURE', cl_env)
  if ( (cl_env /= ' ').and.(trim(cl_env(1:6)) /= 'OBSOUL') ) then
    write(NULOUT,*) 'ERR bator : fichier ',cl_env(1:6),' sans reference'
    STOP 1
  endif
  call getenv('ODB_ANALYSIS_DATE', cl_env)
    read(cl_env(1:8),'(i8)') NDATE
  call getenv('ODB_ANALYSIS_TIME', cl_env)
    read(cl_env(1:8),'(i8)') NRESO
    NRESO=NRESO/10000
endif
close(NULOBI)
write(NULOUT,*)  'Parametres '
write(NULOUT,*)  '   Lecture   = ',cformat,'  ',ctype
write(NULOUT,*)  '   Type base = ',dbname
write(NULOUT,*)  '   NB slot   = ',INBSLOT
write(NULOUT,*)  '   NB pool   = ',INBPOOL
write(NULOUT,*)  '   Date      = ',NDATE
write(NULOUT,*)  '   Heure     = ',NRESO

! - 2 -  lecture des donnees 
!------------------------------
allocate ( ITNBDATA(INBPOOL,JPNOTP,6) )
if (trim(cformat) == 'OBSOUL') then
  call bator_lecobsoul(chaine)  ! allocate interne
else if (trim(cformat) == 'BUFR') then
  if (ctype == '' ) then
    write(NULOUT,801) 
    STOP 1
  endif
  call bator_lecbufr(ctype,chaine) 
else if (trim(cformat) == 'GRIB') then
  if (ctype == '' ) then
    write(NULOUT,801)
    STOP 1
  endif
  call bator_lecgrib(ctype)
else
  write(NULOUT,802)
  STOP 1
endif
allocate ( ITNBOPO (0:INBPOOL) )
allocate ( IT_DATE_SLOT(0:INBSLOT,2) )
ITNBOPO(:)  = 0  ! nb d'obs par pool
call bator_initgene
call bator_leclndiap
call bator_leclloc

! - 3 - Mise en forme des donnees
!-----------------------------------
call bator_saisieloco    ! -> zdataloc
call bator_saisieddr(ITNBDATA)  ! -> itnbdata

! - 4 - declaration pour odb et ouverture
!------------------------------------------
info(1)=1
call opendb(dbname,'NEW',info,size(info))

! - 5 - remplissage des tables
!---------------------------------
write(NULOUT,100) 
if (INBPOOL > 1) call addpoolsdb(INBPOOL-1)
do ipool=1,INBPOOL
  write(NULOUT,*) ' **** Traitement du pool :',ipool,' ****'
  j=int(sum(ITNBOPO(0:ipool-1)))
  INBWAG=int(sum(ZDATALOC(j+1:j+ITNBOPO(ipool),1)))
  ilw=4
  if (ITNBDATA(ipool,NSCATT,1) > 0) ilw=5
  if (ITNBDATA(ipool,NRADAR,1) > 0) ilw=8
  allocate ( ZDATAWAG(INBWAG,ilw) )
!x  allocate ( ZDATAWAG(INBWAG,8) )
  write(NULOUT,*) 'zdatawag ',shape(ZDATAWAG)
  ZDATAWAG(:,:) = RABSO
  call bator_ecrloco(ipool,ITNBDATA)
  call bator_ecrbody(ipool,iw0)  
  call bator_ecrerrstat(ipool) 
  call bator_ecrddrs(ipool,ITNBDATA)
  deallocate ( ZDATAWAG )
  call swapoutdb('x',ipool,.true.)
enddo
write(NULOUT,*)

! - 6 - fermeture base de donnees
!---------------------------------
call closedb(.true.)
STOP  

! - 7 - formats
!---------------------------------
100 format(/,'Definition des tables ',/,23('-')) 
801 format(/,'ERR : type bufr inconnu   cf refdata',/)
802 format(/,'ERR : type de donnees inconnu ',/)

IF (LHOOK) CALL DR_HOOK('BATOR',1,ZHOOK_HANDLE)
STOP
END PROGRAM bator
