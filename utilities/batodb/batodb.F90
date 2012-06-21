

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
!  ITNBDATA : (jpnotp,6)
!------------------------------------------------------
! Modifications
!------------------------------------------------------

#include "tsmbkind.h"
USE BATODB_MODULE, ONLY : RABSI, RABSO, INBOBS, NULOUT, INBSLOT, &
  &  ZDATALOC, ZDATAWAG
USE YOMDB, ONLY : L_debug
USE YOMVAR, ONLY : NUPTRA
USE YOMCOCTP
USE PARDIMO, ONLY : JPNOTP

! - 0 -  declarations et initialisations
!--------------------------------------------
implicit none
! definitions batodb
  INTEGER_M :: INLVT
  INTEGER_M :: ITNBDATA(JPNOTP,6)
  character(len=256) :: env
! definitions odb
  character(len=20) :: dbname 
  INTEGER_M :: info(32), jobs, j

! - 0 -  initialisation des modules 
!------------------------------
  call SETCOMCM(NULOUT)       ! yomcma
  call SUCMOCTP(NULOUT)       ! yomcoctp
  call SUCMAD1                ! yomcmddr
  call SUVNMB(NULOUT)         ! nvnumb
  call SUCST(NULOUT,20000101,0,.false.) ! yomcst
  NUPTRA = -9999              ! yomvar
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

! - 2 -  lecture des donnees 
!------------------------------
  call batodb_lecdata  ! allocate interne
  call batodb_leclndiap
  call batodb_leclloc

! - 3 - Mise en forme des donnees
!-----------------------------------
  call batodb_initdim(INLVT)  ! -> inlvt,zdataloc
  allocate ( ZDATAWAG(INLVT,5) )
  print *,'zdatawag ',size(ZDATAWAG),shape(ZDATAWAG)
  call batodb_saisieloco    ! -> zdataloc
  call batodb_saisieddr(ITNBDATA)  ! -> itnbdata
  do jobs=1,INBOBS
  do j=1,30
    if (ZDATALOC(jobs,j) == RABSI) ZDATALOC(jobs,j) = RABSO
  enddo
  enddo

! - 4 - declaration pour odb et ouverture
!------------------------------------------
  info(1)=1
  call opendb(dbname,'NEW',info,size(info))

! - 5 - remplissage des tables
!---------------------------------
  write(NULOUT,100) 
  call batodb_ecrloco(ITNBDATA)
  call batodb_ecrbody(INLVT,ITNBDATA)  
  call batodb_ecrerrstat(INLVT)  
  call batodb_ecrupdate(INLVT)  
  call batodb_ecrdivers(ITNBDATA)
  write(NULOUT,*)

! - 6 - fermeture base de donnees
!---------------------------------
22 continue
  call closedb(.true.)

! - 7 - formats
!---------------------------------
 100 format(/,'Definition des tables ',/,23('-')) 

STOP
END PROGRAM batodb
