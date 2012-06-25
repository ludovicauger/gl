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
!        Frank Guillaume 06-May 2009 Bugfix (missing allocation)
!------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB,  JPIB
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
USE ODB_MODULE

! - 0 -  declarations et initialisations
!--------------------------------------------
implicit none
INTERFACE
#include "opendb.h"
#include "swapoutdb.h"
#include "closedb.h"
END INTERFACE

! definitions bator
INTEGER(KIND=JPIM), allocatable :: ITNBDATA(:,:,:)
character(len=256) :: cl_env
INTEGER(KIND=JPIM) :: inbfic, ilnsup, jfic, jobs, ierr, nbpooltot, jpool, ipool0
INTEGER(KIND=JPIM) :: rc, myproc, nproc, numfic, iproc, inbo, nbobstot
INTEGER(KIND=JPIM), allocatable :: fic_list(:,:), inbfic_loc(:)
INTEGER(KIND=JPIM), allocatable :: pool_list(:,:),inbpool_loc(:)
! definitions odb
character(len=20) :: dbname
character(len=3) :: type_open
character(len=1) :: cdname
INTEGER(KIND=JPIM) :: info(32), j, iw0, ilw, ilzw
INTEGER(KIND=JPIB) :: jw, kulnam
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! - 0 -  initialisation des modules 
!------------------------------
IF (LHOOK) CALL DR_HOOK('BATOR',0,ZHOOK_HANDLE)
rc=ODB_init(myproc=myproc,nproc=nproc)
!x call SETCOMCM(BATOUT)       ! yomcma
!x call SUCMOCTP(BATOUT)       ! yomcoctp
!x call SUCMAD1                ! yomcmddr
!x call SUVNMB(BATOUT)         ! nvnumb
! pas recommandé  call SUMPINI(kulnam)        ! yomlun
!x call SUDYNCORE          ! yomdyncore
!x call SUCST(BATOUT,20000101,0,0) ! yomcst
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
  nbpooltot=1
  if (cl_env /= ' ') read(cl_env(1:2),'(i2)') nbpooltot
call getenv('BATOR_BASE',cl_env)
  ipool0=0 ; type_open='NEW'
  if (cl_env /= ' ') then
    if (trim(cl_env) == 'OLD') then
      ipool0=-1 ; type_open='OLD'
    endif
  endif  
call getenv('BATOR_LAMFLAG',cl_env)
  LAMFLAG = (trim(cl_env) == '1')
! lecture du contenu de refdata et controles de coherences
call bator_lecrefdata(inbfic) ! + init complementaires 
if (inbfic < nproc) then
  write(BATOUT,803) nproc,inbfic; STOP 1
endif
if (myproc == 1) then
  write(BATOUT,100)
  write(BATOUT,*)  'Parametres ',inbfic
  do jfic=1,inbfic
    write(BATOUT,*)  '   Lecture   = ',TREF_FICOBS(jfic)%format,'  ', &
      & TREF_FICOBS(jfic)%nomfic,'-',TREF_FICOBS(jfic)%type
  enddo
  write(BATOUT,*)  '   Type base = ',dbname
  write(BATOUT,*)  '   NB slot   = ',INBSLOT
  write(BATOUT,*)  '   NB pool   = ',nbpooltot
  write(BATOUT,*)  '   Date      = ',NDATE
  write(BATOUT,*)  '   Heure     = ',NRESO
  call flush(BATOUT)
endif

! - 2 -  lecture initiale des donnees 
!------------------------------------------
call bator_leclndiap
call bator_leclloc
allocate(fic_list(nproc,inbfic))
allocate(inbfic_loc(nproc)) ; inbfic_loc(:)=0
do jfic=1,inbfic
  iproc=mod(jfic+nproc-1,nproc)+1
  inbfic_loc(iproc) = inbfic_loc(iproc) + 1
  fic_list(iproc,inbfic_loc(iproc)) = jfic
enddo
allocate(inbpool_loc(nproc)) ; inbpool_loc(:)=0
allocate(pool_list(nproc,nbpooltot))
do jpool=1,nbpooltot
  iproc=mod(jpool+nproc-1,nproc)+1
  inbpool_loc(iproc) = inbpool_loc(iproc) + 1
  pool_list(iproc,inbpool_loc(iproc)) = jpool
enddo
INBPOOL=inbpool_loc(myproc)

INBOBS=0 ; INBWTOT=0 
do jfic=1,inbfic_loc(myproc)
  numfic=fic_list(myproc,jfic)
  if (trim(TREF_FICOBS(numfic)%format) == 'OBSOUL') then
    call bator_lecobsoul0(numfic)  
  else if (trim(TREF_FICOBS(numfic)%format) == 'BUFR') then
    call bator_lecbufr0(numfic)
  else if (trim(TREF_FICOBS(numfic)%format) == 'GRIB') then 
    call bator_lecgrib0(numfic)
  endif
  INBOBS=INBOBS+TREF_FICOBS(numfic)%nbobs
  INBWTOT=INBWTOT+TREF_FICOBS(numfic)%nbwag
enddo 

! - 3 -  allocation des tableaux  
!----------------------------------------------
ilnsup=0; ilw=0 
do jfic=1,inbfic
  ilnsup=max0(iabs(ilnsup),iabs(TREF_FICOBS(jfic)%ilsup))
  ilw=max0(ilw,iabs(TREF_FICOBS(jfic)%ilwag))
enddo
if (INBOBS > 0) then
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
  allocate ( ZWAGON (INBWTOT,ilw) )  ! obsoul
    ZWAGON(:,:)=RABSO
endif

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
do jfic=1,inbfic_loc(myproc)
  numfic=fic_list(myproc,jfic)
  if (trim(TREF_FICOBS(numfic)%format) == 'OBSOUL') then
    write(BATOUT,201) 'OBSOUL.'//trim(TREF_FICOBS(numfic)%nomfic)
    call bator_lecobsoul(numfic,jobs,jw) 
  else if (trim(TREF_FICOBS(numfic)%format) == 'BUFR') then
    write(BATOUT,202) 'BUFR.'//trim(TREF_FICOBS(numfic)%nomfic), &
     & trim(TREF_FICOBS(numfic)%type)
     call bator_lecbufr(numfic,jobs,jw) 
  else if (trim(TREF_FICOBS(numfic)%format) == 'GRIB') then
    write(BATOUT,203) 'GRIB.'//trim(TREF_FICOBS(numfic)%nomfic), &
     & trim(TREF_FICOBS(numfic)%type)
    call bator_lecgrib(numfic,jobs,jw)
  else
    write(BATOUT,801) ; STOP 1
  endif
enddo 
INBOBS=jobs ; INBWTOT=jw

if (INBOBS > 0) then
  WHERE (ZENT(1:INBOBS,:) == RABSI) ZENT(1:INBOBS,:)=RABSO
  if (lexsup) then
    WHERE (ZENTSUP(1:INBOBS,:) == RABSI) ZENTSUP(1:INBOBS,:)=RABSO
  endif
  WHERE (ZWAGON(1:INBWTOT,:) == RABSI) ZWAGON(1:INBWTOT,:)=RABSO
  ZENT(1:INBOBS,NCIZON)=0

! - 5 - Mise en forme des donnees
!-----------------------------------
  if (LAMFLAG) call bator_lamflag
  if (LELIM.or.LAMFLAG) call bator_elim
endif
write(BATOUT,204) INBOBS,INBWTOT

nbobstot=INBOBS
if (nproc > 1) then
  if (myproc ==1 ) then
    do iproc=2,nproc
      call MPL_RECV(inbo,ktag=211)
      nbobstot=nbobstot+inbo
    enddo
  else
    call MPL_SEND(INBOBS,kdest=1,ktag=211)
  endif
  if ((myproc ==1 ).and.(nbobstot <= 0)) then
    write(BATOUT,802) ; STOP
  endif
endif

allocate ( ITNBOPO (0:INBPOOL) )
ITNBOPO(:)  = 0  ! nb d'obs par pool
if (INBOBS > 0) then
  call bator_initgene
  call bator_saisieloco    ! -> zdataloc
  call bator_saisieddr(ITNBDATA)  ! -> itnbdata
  if (myproc == 1) write(BATOUT,205) nbobstot
  ! lecture eventuelle radar_station (obsoul) / unicite
  if(sum(ITNBDATA(:,NRADAR,1)) > 0) call bator_saisieradsta
endif

! - 6 - declaration pour odb et ouverture
!------------------------------------------
info=0 ; info(1)=1
call opendb(dbname,type_open,info,size(info)) ! 1 pool / proc
if(mctx_debug_proc > 0) write(BATOUT,300) 
if (ipool0 == 0) then ! base new
  if (nbpooltot > 1) call addpoolsdb(nbpooltot-nproc) !new
else
  if (nbpooltot > 0) call addpoolsdb(nbpooltot) ! old 
  ipool0=info(1) ! old
endif

! - 7 - remplissage des tables
!---------------------------------
iw0=0
do jpool=1,INBPOOL
  NUMPOOL=pool_list(myproc,jpool) + ipool0
  if (ITNBOPO(jpool) == 0) then
     write(BATOUT,804) NUMPOOL; cycle
  endif
  if(mctx_debug_proc > 0) write(BATOUT,*) ' **** Traitement du pool :',NUMPOOL,' ****'
  j=int(sum(ITNBOPO(0:jpool-1)))
  INBWAG=int(sum(ZDATALOC(j+1:j+ITNBOPO(jpool),1)))
  if (INBWAG < 0 ) then
    write(BATOUT,802) ; STOP 1
  endif
  ilzw=3   ! dimensionnement du tableau de travail 
  if (ITNBDATA(jpool,NSCATT,1) > 0) ilzw=max(ilzw,13)
  if (ITNBDATA(jpool,NRADAR,1) > 0) ilzw=max(ilzw,9) ! Claudia from 8 to 9 to save azimuth  03/12/07
  allocate ( ZDATAWAG(INBWAG,ilzw) )
  if(mctx_debug_proc > 0) write(BATOUT,*) 'zdatawag ',shape(ZDATAWAG)
  ZDATAWAG(:,:) = RABSO
  call bator_ecrloco(jpool,ITNBDATA)
  call bator_ecrbody(jpool,iw0)  
  call bator_ecrerrstat(jpool) 
  call bator_ecrgene(jpool)  ! desc, ddrs
  deallocate ( ZDATAWAG )
  cdname='*'; call swapoutdb(cdname,NUMPOOL,.true.)
enddo
write(BATOUT,*)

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
204 format(' INBOBS = ',i8,'  INBWAG = ',i12)
205 format(/,' Decompte global : nb obs = ',i8,/)
300 format(/,'****** Definition des tables ******',/,23('-')) 
801 format(/,'ERR : type de donnees inconnu ',/)
802 format(/,'ERR : nb de wagon > 2147483647',/)
803 format(/,'ERR : bator nbproc =',i2,' > nbfic',i2,/)
804 format(/,'WARNING : bator - pas de donnees sur pool ',i2,/)
805 format(/,'WARNING : bator - Pas de donnees ',/)

END PROGRAM bator
