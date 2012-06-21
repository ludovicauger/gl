
PROGRAM batodb

!------------------------------------------------------
! batodb.F90   passage de l'ascii oulan au cma_odb
!
!  D. Puech   CNRM/GMAP/AAD    12/1999
!------------------------------------------------------
!  ZDATALOC : (jobs,i)
!             1 = nb de wagon apres mise a jour
!             2 = ioch
!             11-21 : partie optionnelle loco
!  ITNBDATA : (nbpool,jpnotp,6)
!------------------------------------------------------
! Modifications
!------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE
USE YOMDB
USE YOMVAR, ONLY : NUPTRA
USE YOMCOCTP
USE PARDIMO, ONLY : JPNOTP

! - 0 -  declarations et initialisations
!--------------------------------------------
implicit none
! definitions batodb
  INTEGER_M, allocatable :: ITNBDATA(:,:,:)
  character(len=256) :: env
! definitions odb
  character(len=20) :: dbname 
  INTEGER_M :: info(32), jobs, j, ipool

! - 0 -  initialisation des modules 
!------------------------------
  call SETCOMCM(NULOUT)       ! yomcma
  call SUCMOCTP(NULOUT)       ! yomcoctp
  call SUCMAD1                ! yomcmddr
  call SUVNMB(NULOUT)         ! nvnumb
  call SUCST(NULOUT,20000101,0,.false.) ! yomcst
  NUPTRA = -9999              ! yomvar
  L_swapout=.true.
  call batodb_initloc

! - 1 -  parametres d'execution
!---------------------------------
  call getenv('ODB_CMA',env)
  if (env /= ' ') dbname = trim(env)
  call getenv('TO_ODB_DEBUG', env)
  L_debug = (trim(env) == '1')
  call getenv('BATODB_NBSLOT',env)
  INBSLOT=7
  if (env /= ' ') read(env(1:1),'(i1)') INBSLOT
  call getenv('BATODB_NBPOOL',env)
  INBPOOL=1
  if (env /= ' ') read(env(1:2),'(i2)') INBPOOL
  call getenv('TIME_INIT_YYYYMMDD', env)
  read(env(1:8),'(i8)') TIME_INIT_YYYYMMDD
  call getenv('TIME_INIT_HHMMSS', env)
  read(env(1:8),'(i8)') TIME_INIT_HHMMSS

! - 2 -  lecture des donnees 
!------------------------------
  allocate ( ITNBDATA(INBPOOL,JPNOTP,6) )
  call batodb_lecdata  ! allocate interne
  call batodb_leclndiap
  call batodb_leclloc

! - 3 - Mise en forme des donnees
!-----------------------------------
  call batodb_initsst
  call batodb_saisieloco    ! -> zdataloc
  call batodb_saisieddr(ITNBDATA)  ! -> itnbdata
  do jobs=1,INBOBS
  do j=1,ubound(ZDATALOC,2)
    if (ZDATALOC(jobs,j) == RABSI) ZDATALOC(jobs,j) = RABSO
  enddo
  enddo

! - 4 - declaration pour odb et ouverture
!------------------------------------------
  info(1)=INBPOOL
  call opendb(dbname,'NEW',info,size(info))

! - 5 - remplissage des tables
!---------------------------------
  write(NULOUT,100) 
  do ipool=1,INBPOOL
    write(NULOUT,*) ' **** Traitement du pool :',ipool,' ****'
    j=int(sum(ITNBOPO(0:ipool-1)))
    INBWAG=int(sum(ZDATALOC(j+1:j+ITNBOPO(ipool),1)))
    allocate ( ZDATAWAG(INBWAG,4) )
    write(NULOUT,*) 'zdatawag ',shape(ZDATAWAG)
    ZDATAWAG(:,4) = RABSO
    call batodb_ecrloco(ipool,ITNBDATA)
    call batodb_ecrbody(ipool,ITNBDATA)  
    call batodb_ecrerrstat(ipool)
    call batodb_ecrupdate(ipool)
    call batodb_ecrdivers(ipool,ITNBDATA)
    deallocate ( ZDATAWAG )
  enddo
  write(NULOUT,*)

! - 6 - fermeture base de donnees
!---------------------------------
  call closedb(.true.)

! - 7 - formats
!---------------------------------
 100 format(/,'Definition des tables ',/,23('-')) 

STOP
END PROGRAM batodb
