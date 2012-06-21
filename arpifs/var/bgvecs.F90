subroutine bgvecs

!*** *BGVECS* - Random backgound vectors.

!   Purpose.
!   --------

!      To estimate variances of background error.
!      If NBGVECS.gt.0 then a random sample of vectors is generated
!      drawn from the same distribution as the background errors. The
!      variances of the sample are estimates of variances of the
!      population. The estimates are filtered to reduce the noise.

!      If NBGVECS.eq.0 then the variances for variables which are
!      explicit are simply copied from the background error buffer FCEBUF,
!      and the variances for variables which are implicit are estimated
!      by applying some (fairly crude) scaling to the explicit ones.

!   Interface.
!   ----------

!      CALL BGVECS

!   Externals.
!   ----------
!              CHAVARIN
!              SETRAN
!              RANDOM_NUMBERS
!              WRMLPP
!              PPFLUSH
!              PPCLOSE
!              STEPO
!              SC2RDG
!              SC2WRG
!              SCALEAE
!              WRITESD

!   Reference.
!   ----------
!      None yet!

!   Author.
!   -------
!      Mike Fisher *ECMWF*

!   Modifications.
!   --------------
!        Original  94-12-02
!     L.Isaksen    95-06-06 : Reordering of spectral arrays
!     M.Fisher     95-09-20 : Output vectors in GRIB format
!     L.Isaksen    96-05-05 : Adapted for Message Passing
!     E.Andersson  96-08-01 : Precalculated SQRT(SCALP)
!     E.Andersson  98-02-04 : Sigma_b and BgQC for radiances
!     Y.Tremolet   00-08-15 : module TRAJECTORY
!     M.Fisher     02-09-30 : RANDOM_NUMBERS module
!     G.Desroziers 02-09-16 : also treat Aladin mean wind trajectory
!     Y.Tremolet   02-08-05 : Use control_vectors.
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCT0   , ONLY : LFDBOP   ,LOBS
USE YOMCVA   , ONLY : RSCALPSQRT_DV
USE YOMVAR   , ONLY : NBGVECS  ,MBGVEC   ,NOANEF    ,LTWBGV   ,LWRIBVEC ,&
            &LBGTRUNC ,LBGM     ,LBGOBS
USE YOMJG    , ONLY : LSUBBG    ,NOFCEF
USE YOMGEM   , ONLY : NGPTOT
USE YOMFCEB  , ONLY : NFCEBVO  ,NFCEBQ   ,FCEBUF
USE YOMANEB  , ONLY : NANEBQ   ,NANEBVO  ,ANEBUF
USE YOMMP    , ONLY : NOUTTYPE
USE YOMIO    , ONLY : LPPTSF
USE YOMVRTL  , ONLY : L131TL
USE YOMSP    , ONLY : SP5A3    ,SP5A2
USE TRAJECTORY, ONLY: ltrajgp, get_traj_spec
USE RANDOM_NUMBERS
USE CONTROL_VECTORS

IMPLICIT NONE

!    DUMMY REAL
REAL_B :: ZDUM(1,1)
REAL_B :: zane(NPROMA,NOANEF),zfce(NPROMA,NOFCEF)
REAL_B, ALLOCATABLE :: zchi(:)

type(control_vector) :: zchi_dv

!     LOCAL INTEGER SCALARS
INTEGER_M :: iendc, IOUTTYPE, ipct, istc, jk, jkglo, jlev, jn

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL131TL, llfdbop, LLOBS, LLPPTSF

!     LOCAL REAL SCALARS
REAL_B :: zrnbg

INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

!              1. Randomization Estimate
!              -------------------------

! Preset anebuf to 0

CALL GSTATS(1955,0)
ipct=1
do jkglo=1,NGPTOT,NPROMA
  istc=1
  iendc=min(NPROMA,NGPTOT-jkglo+1)
  zane(istc:iendc,:) = _ZERO_

  call SC2WRG (ANEBUF,ipct,jkglo,istc,iendc,zane)
enddo
CALL GSTATS(1955,1)


IF (NBGVECS > 0) THEN

  if (LWRIBVEC) then
    LTWBGV = .true.
    llfdbop = LFDBOP
    LFDBOP = .false.
    IOUTTYPE=NOUTTYPE
    NOUTTYPE=1
    LLPPTSF = LPPTSF
    LPPTSF = .TRUE.
    CALL SUPP (' ')
  endif

!--- Take Bg to Fourier space.
  IF(.NOT.(LBGM .OR. LTRAJGP)) THEN
    CALL GSTATS(15,0)
    CALL get_traj_spec(SP5A3,SP5A2,ZDUM)
    CALL GSTATS(15,1)
    call STEPO('0E0000000')
  ENDIF

!--- loop over random vectors
  call allocate_ctlvec(zchi_dv)
  ALLOCATE(zchi(zchi_dv%nsizeg))

  LL131TL=L131TL
  LLOBS=LOBS
  L131TL=.FALSE.
  LOBS=.FALSE.
  do jn=1,NBGVECS
    MBGVEC = jn

!--- generate random vector in 'chi' space

    CALL GSTATS(1955,0)
    CALL SETRAN (jn)
    call gaussian_distribution (zchi)
    zchi_dv = zchi
    zchi_dv%data = zchi_dv%data * RSCALPSQRT_DV%data

!--- transform to model variable space

    LSUBBG = .false.
    CALL GSTATS(1955,1)
    call CHAVARIN (zchi_dv)
    LSUBBG = .true.

!--- Integrate TL model
    IF(LBGM) call CNT3TL

!--- transform to grid space and accumulate variances

!--- radiance computation needs trajectory, so use TL routines.

    CALL SETRAN (jn+10000)
    call STEPOTL('0AA00A000')

!--- write out vector

    if (LWRIBVEC) then
      call wrmlpp ('?')
      call PPFLUSH
      call PPCLOSE
    endif
  enddo

  call deallocate_ctlvec(zchi_dv)
  DEALLOCATE(zchi)
  L131TL=LL131TL
  LOBS=LLOBS

  if (LWRIBVEC) then
    LTWBGV = .false.
    LFDBOP = llfdbop
    NOUTTYPE=IOUTTYPE
    LPPTSF = LLPPTSF
    CALL SUPP (' ')
  endif

!--- Divide sum of squares by the number of vectors

  zrnbg = _ONE_/real(NBGVECS,JPRB)
  call scaleae (zrnbg)
ENDIF

!-----------------------------------------------------------------------

!              2. Copy Explicit Variances from FCEBUF
!              --------------------------------------

IF(NBGVECS == 0) THEN

  ipct=1
  do jkglo=1,NGPTOT,NPROMA
    istc=1
    iendc=min(NPROMA,NGPTOT-jkglo+1)
    call SC2RDG (FCEBUF,ipct,jkglo,istc,iendc,zfce)

    zane(istc:iendc,:) = _ZERO_

    do jk=istc,iendc
      do jlev=1,NFLEVG
        zane(jk,jlev+NANEBVO) = zfce(jk,jlev+NFCEBVO)**2
        zane(jk,jlev+NANEBQ ) = zfce(jk,jlev+NFCEBQ )**2
      enddo
    enddo

    call SC2WRG (ANEBUF,ipct,jkglo,istc,iendc,zane)
  enddo


!--- Estimate variances for variables implicit in Jb

  call ESTSIGA ('bg')
ENDIF

!--- filter to reduce the random noise.

if (LBGTRUNC) call FLTBGERR

return
end
