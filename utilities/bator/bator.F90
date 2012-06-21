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
!        R.El khatib & NEC 02-Aug-2006 MPL_END
!------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE
USE BATOR_DECODBUFR_MOD
USE BATOR_ECRITURES_MOD
USE BATOR_IMPR_MOD
USE BATOR_INIT_MOD
USE BATOR_LECTURES_MOD
USE BATOR_SAISIES_MOD
USE BATOR_UTIL_MOD
USE YOMDB  
USE YOMCOCTP  , ONLY : NSCATT, NRADAR
USE CONTEXT, ONLY : mctx_debug_proc
USE PARDIMO, ONLY : JPNOTP
USE MPL_MODULE

! - 0 -  declarations et initialisations
!--------------------------------------------
implicit none
! definitions bator
INTEGER(KIND=JPIM), allocatable :: ITNBDATA(:,:,:)
character(len=256) :: cl_env
INTEGER(KIND=JPIM) :: inbfic, ilnsup, jfic, jobs, ierr
! definitions odb
character(len=20) :: dbname
character(len=3) :: type_open
INTEGER(KIND=JPIM) :: info(32), j, ipool, iw0, ilw, jw
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! - 0 -  initialisation des modules 
!------------------------------
IF (LHOOK) CALL DR_HOOK('BATOR',0,ZHOOK_HANDLE)
call MPL_INIT
call SETCOMCM(NULOUT)       ! yomcma
call SUCMOCTP(NULOUT)       ! yomcoctp
call SUCMAD1                ! yomcmddr
call SUVNMB(NULOUT)         ! nvnumb
call SUCST(NULOUT,20000101,0,.false.) ! yomcst
call bator_initloc

! - 1 -  parametres d'execution
!---------------------------------
call getenv('ODB_CMA',cl_env)
  if (cl_env /= ' ') dbname = trim(cl_env)
call getenv('TO_ODB_DEBUG', cl_env)
  L_debug = (trim(cl_env) == '1')
call getenv('BATOR_NBSLOT',cl_env)
  INBSLOT=0
  if (cl_env /= ' ') read(cl_env(1:2),'(i2)') INBSLOT
call getenv('BATOR_NBPOOL',cl_env)
  INBPOOL=1
  if (cl_env /= ' ') read(cl_env(1:2),'(i2)') INBPOOL
call getenv('BATOR_BASE',cl_env)
  IPOOL0=0 ; type_open='NEW'
  if (cl_env /= ' ') then
    if (trim(cl_env) == 'OLD') then
      IPOOL0=-1 ; type_open='OLD'
    endif
  endif  
call getenv('BATOR_LAMFLAG',cl_env)
  LAMFLAG = (trim(cl_env) == '1')
! lecture du contenu de refdata et controles de coherences
call bator_lecrefdata(inbfic)
write(NULOUT,100)
write(NULOUT,*)  'Parametres '
do jfic=1,inbfic
  write(NULOUT,*)  '   Lecture   = ',TREF_FICOBS(jfic)%format,'  ', &
    & TREF_FICOBS(jfic)%nomfic,'-',TREF_FICOBS(jfic)%type
enddo
write(NULOUT,*)  '   Type base = ',dbname
write(NULOUT,*)  '   NB slot   = ',INBSLOT
write(NULOUT,*)  '   NB pool   = ',INBPOOL
write(NULOUT,*)  '   Date      = ',NDATE
write(NULOUT,*)  '   Heure     = ',NRESO
call flush(NULOUT)

! - 2 -  lecture initiale des donnees 
!------------------------------------------
call bator_leclndiap
call bator_leclloc
INBOBS=0 ; INBWAG=0
do jfic=1,inbfic
  if (trim(TREF_FICOBS(jfic)%format) == 'OBSOUL') then
    call bator_lecobsoul0(jfic)  
  else if (trim(TREF_FICOBS(jfic)%format) == 'BUFR') then
    call bator_lecbufr0(jfic)
  else if (trim(TREF_FICOBS(jfic)%format) == 'GRIB') then 
    call bator_lecgrib0(jfic)
  endif
enddo 

! - 3 -  allocation des tableaux  
!----------------------------------------------
ilnsup=0; ilw=0
do jfic=1,inbfic
  ilnsup=max0(iabs(ilnsup),iabs(TREF_FICOBS(jfic)%ilsup))
  ilw=max0(ilw,iabs(TREF_FICOBS(jfic)%ilwag))
enddo
allocate ( CLSID  (INBOBS) )    ! obsoul
allocate ( ZENT (INBOBS,NCILET) )  ! obsoul
  ZENT(:,:)=RABSO
lexsup=.false.
if (ilnsup == 999) then
  allocate ( ZENTSUP (INBOBS,JPNBSUP) )  ! obsoul
  lexsup=.true. ; ZENTSUP(:,:)=RABSO
else if (ilnsup /= 0) then
  allocate ( ZENTSUP (INBOBS,iabs(ilnsup)) )  ! obsoul
  lexsup=.true. ; ZENTSUP(:,:)=RABSO
endif
allocate ( ZWAGON (INBWAG,ilw) )  ! obsoul
  ZWAGON(:,:)=RABSO

! - 4 -  lecture  des donnees - reajustement INBOBS 
!---------------------------------------------------
if (INBSLOT > 0) then
  allocate ( IT_DATE_SLOT(0:INBSLOT,2) )
  call bator_initdate
else
  IDATDEB=0 ; IDATFIN=900000000
endif
allocate ( ITNBDATA(INBPOOL,JPNOTP,6) )
jobs=0 ; jw=0
do jfic=1,inbfic
  if (trim(TREF_FICOBS(jfic)%format) == 'OBSOUL') then
    write(NULOUT,201) 'OBSOUL.'//trim(TREF_FICOBS(jfic)%nomfic)
    call bator_lecobsoul(jfic,jobs,jw) 
  else if (trim(TREF_FICOBS(jfic)%format) == 'BUFR') then
    write(NULOUT,202) 'BUFR.'//trim(TREF_FICOBS(jfic)%nomfic), &
     & trim(TREF_FICOBS(jfic)%type)
     call bator_lecbufr(jfic,jobs,jw) 
  else if (trim(TREF_FICOBS(jfic)%format) == 'GRIB') then
    write(NULOUT,203) 'GRIB.'//trim(TREF_FICOBS(jfic)%nomfic), &
     & trim(TREF_FICOBS(jfic)%type)
    call bator_lecgrib(jfic,jobs,jw)
  else
    write(NULOUT,801) ; STOP 1
  endif
enddo 
INBOBS=jobs 

WHERE (ZENT(:,:) == RABSI) ZENT(:,:)=RABSO
if (lexsup) then
  WHERE (ZENTSUP(:,:) == RABSI) ZENTSUP(:,:)=RABSO
endif
WHERE (ZWAGON(:,:) == RABSI) ZWAGON(:,:)=RABSO
ZENT(:,NCIZON)=0

! - 5 - Mise en forme des donnees
!-----------------------------------
if (LAMFLAG) call bator_lamflag
if (LELIM.or.LAMFLAG) call bator_elim
if (INBOBS <= 0) then
  write(NULOUT,802) ; STOP
endif
         
allocate ( ITNBOPO (0:INBPOOL) )
ITNBOPO(:)  = 0  ! nb d'obs par pool
call bator_initgene
call bator_saisieloco    ! -> zdataloc
call bator_saisieddr(ITNBDATA)  ! -> itnbdata

! - 6 - declaration pour odb et ouverture
!------------------------------------------
info=0 
call opendb(dbname,type_open,info,size(info))

! - 7 - remplissage des tables
!---------------------------------
iw0=0
if(mctx_debug_proc > 0) write(NULOUT,300) 
! lecture eventuelle radar_station (obsoul) / unicité 
if(sum(ITNBDATA(:,NRADAR,1)) > 0) call bator_saisieradsta
if (IPOOL0 == 0) then ! base new
  if (INBPOOL > 1) call addpoolsdb(INBPOOL-1) !new
else
  if (INBPOOL > 0) call addpoolsdb(INBPOOL) ! old 
  IPOOL0=info(1) ! old
endif
do ipool=1,INBPOOL
  if(mctx_debug_proc > 0) write(NULOUT,*) ' **** Traitement du pool :',ipool+IPOOL0,' ****'
  j=int(sum(ITNBOPO(0:ipool-1)))
  INBWAG=int(sum(ZDATALOC(j+1:j+ITNBOPO(ipool),1)))
  ilw=4   
  if (ITNBDATA(ipool,NSCATT,1) > 0) ilw=max(ilw,14)
  if (ITNBDATA(ipool,NRADAR,1) > 0) ilw=max(ilw,8)
  allocate ( ZDATAWAG(INBWAG,ilw) )
  if(mctx_debug_proc > 0) write(NULOUT,*) 'zdatawag ',shape(ZDATAWAG)
  ZDATAWAG(:,:) = RABSO
  call bator_ecrloco(ipool,ITNBDATA)
  call bator_ecrbody(ipool,iw0)  
  call bator_ecrerrstat(ipool) 
  call bator_ecrgene(ipool)  ! desc, ddrs
  deallocate ( ZDATAWAG )
  call swapoutdb('*',ipool+IPOOL0,.true.)
enddo
write(NULOUT,*)

! - 8 - fermeture base de donnees
!---------------------------------
call closedb(.true.)
call MPL_END(ierr)

IF (LHOOK) CALL DR_HOOK('BATOR',1,ZHOOK_HANDLE)
STOP  

! - 9 - formats
!---------------------------------
100 format(/,'****** Traitement initial ****** ')
201 format(/,'Traitement du fichier ',a17)
202 format(/,'Traitement du fichier ',a17,' - type :',a16)
203 format(/,'Traitement du fichier ',a17,' - type :',a16)
300 format(/,'****** Definition des tables ******',/,23('-')) 
801 format(/,'ERR : type de donnees inconnu ',/)
802 format(/,'WARNING : bator - Pas de donnees ',/)

END PROGRAM bator
