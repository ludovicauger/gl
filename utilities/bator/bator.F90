
PROGRAM bator

!------------------------------------------------------
! bator.F90   passage de l'ascii oulan au cma_odb

!  D. Puech   CNRM/GMAP/AAD    12/1999
!------------------------------------------------------
!  ZDATALOC : (jobs,i)
!             1 = nb de wagon apres mise a jour
!             2 = ioch
!             11-21 : partie optionnelle loco
!  ITNBDATA : (nbpool,jpnotp,6)
!------------------------------------------------------
! Modifications
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE
USE YOMDB
USE YOMCOCTP
USE PARDIMO, ONLY : JPNOTP

! - 0 -  declarations et initialisations
!--------------------------------------------
implicit none
! definitions bator
INTEGER(KIND=JPIM), allocatable :: ITNBDATA(:,:,:)
character(len=256) :: CL_ENV
! definitions odb
character(len=20) :: CL_DBNAME 
INTEGER(KIND=JPIM) :: info(32), jobs, j, ipool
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

! - 1 -  parametres d'execution
!---------------------------------
call getenv('ODB_CMA',CL_ENV)
if (CL_ENV /= ' ') CL_DBNAME = trim(CL_ENV)
call getenv('TO_ODB_DEBUG', CL_ENV)
L_debug = (trim(CL_ENV) == '1')
call getenv('BATOR_NBSLOT',CL_ENV)
INBSLOT=7
if (CL_ENV /= ' ') read(CL_ENV(1:2),'(i2)') INBSLOT
call getenv('BATOR_NBPOOL',CL_ENV)
INBPOOL=1
if (CL_ENV /= ' ') read(CL_ENV(1:2),'(i2)') INBPOOL
call getenv('TIME_INIT_YYYYMMDD', CL_ENV)
read(CL_ENV(1:8),'(i8)') TIME_INIT_YYYYMMDD
call getenv('TIME_INIT_HHMMSS', CL_ENV)
read(CL_ENV(1:8),'(i8)') TIME_INIT_HHMMSS
write(NULOUT,*)  'NB slot = ',INBSLOT

! - 2 -  lecture des donnees 
!------------------------------
allocate ( ITNBDATA(INBPOOL,JPNOTP,6) )
call bator_lecdata  ! allocate interne
if (INBOBS == 0) then
  write(NULOUT,*) 'bator_lecdata : pas de donnees '
  STOP 1
endif
call bator_leclndiap
call bator_leclloc

! - 3 - Mise en forme des donnees
!-----------------------------------
call bator_initsst
call bator_saisieloco    ! -> zdataloc
call bator_saisieddr(ITNBDATA)  ! -> itnbdata
do jobs=1,INBOBS
  do j=1,ubound(ZDATALOC,2)
    if (ZDATALOC(jobs,j) == RABSI) ZDATALOC(jobs,j) = RABSO
  enddo
enddo

! - 4 - declaration pour odb et ouverture
!------------------------------------------
info(1)=1
call opendb(CL_DBNAME,'NEW',info,size(info))

! - 5 - remplissage des tables
!---------------------------------
write(NULOUT,100) 
if (INBPOOL > 1) call addpoolsdb(INBPOOL-1)
do ipool=1,INBPOOL
  write(NULOUT,*) ' **** Traitement du pool :',ipool,' ****'
  j=int(sum(ITNBOPO(0:ipool-1)))
  INBWAG=int(sum(ZDATALOC(j+1:j+ITNBOPO(ipool),1)))
  allocate ( ZDATAWAG(INBWAG,5) )
  write(NULOUT,*) 'zdatawag ',shape(ZDATAWAG)
  ZDATAWAG(:,:) = RABSO
  call bator_ecrloco(ipool,ITNBDATA)
  call bator_ecrbody(ipool,ITNBDATA)  
  call bator_ecrerrstat(ipool)
  call bator_ecrddrs(ipool,ITNBDATA)
  deallocate ( ZDATAWAG )
  call swapoutdb('x',ipool,.true.)
enddo
write(NULOUT,*)

! - 6 - fermeture base de donnees
!---------------------------------
call closedb(.true.)

! - 7 - formats
!---------------------------------
100 format(/,'Definition des tables ',/,23('-')) 

STOP
IF (LHOOK) CALL DR_HOOK('BATOR',1,ZHOOK_HANDLE)
END PROGRAM bator
