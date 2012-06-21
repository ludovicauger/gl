!=====================================================================

FUNCTION FSIGDZ(PETZS,PETZI,PS,PI,PKZ)  ! bator_yomfonc

#include "tsmbkind.h"
implicit none
  REAL_B FSIGDZ
  REAL_B PETZS,PETZI,PS,PI,PKZ

  FSIGDZ = SQRT( PETZS**2 + PETZI**2 &
& - 2. *PETZS*PETZI/(_ONE_ + PKZ * ((PI-PS) * (PI-PS))) )

RETURN
END FUNCTION FSIGDZ

!=====================================================================

SUBROUTINE CMALEN(icmalen,ilenobs,ilenddr)

#include "tsmbkind.h"
USE BATODB_MODULE, ONLY : INBOBS, ZDATALOC

implicit none

  INTEGER_M jobs, iotp, icmalen, icmawg, ilenobs, ilenddr

  ilenobs=15684
  ilenddr=3072
  icmalen=0
  do jobs=1, INBOBS
    iotp=int(ZDATALOC(jobs,3))
    icmalen = icmalen + 42  ! loco standard
    if (iotp == 7) icmalen = icmalen + 357   ! tovs preproc et brut
    icmawg = 36  ! 20 + 3*4+3 + 1
    if (iotp == 1) icmawg = icmawg + 1
    if ((iotp == 5).or.(iotp == 6)) icmawg = icmawg + 4
    if (iotp == 7) icmawg = icmawg + 3
    icmalen = icmalen + icmawg*int(ZDATALOC(jobs,1))
  enddo

RETURN
END
