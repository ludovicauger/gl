!=======================================================================
!
!  Auteur        : D. Puech  CNRM/GMAP/AAD
!
!=======================================================================
! 22/05/2001 : V1 : calcul des fcq avec odb
!=======================================================================

MODULE FCQODB_MODULE

USE PARDIMO, ONLY : JPNOTP
#include "tsmbkind.h"
implicit none

  INTEGER_M, PARAMETER :: JPDIMCQ = 30, JPNMCQ = 30, JPNBLAT = 36
  INTEGER_M :: NCQFCO, NCQFPC, NCQFPI, NCQFIN     ! qakeki   init locale
  INTEGER_M :: NCUT2M, NCUH2M, NCUSST             ! qakeki   init locale
  INTEGER_M :: NULOUT, NULCQ
  INTEGER_M :: IPOS(JPNOTP,200), IDEM(0:2,0:2)
  REAL_B :: RMDI, RADDEG
  CHARACTER CFCQBDM*7, CLDATE*8, CLHEUR*10

END MODULE FCQODB_MODULE

