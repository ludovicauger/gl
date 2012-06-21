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
!              GASDEV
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

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NFLEVG   ,NPROMA
USE YOMCT0   , ONLY : LFDBOP   ,LMESSP   ,LOBS
USE YOMCT1   , ONLY : LTRAJGP
USE YOMCVA   , ONLY : NVADIM   ,SCALP    ,SCALPSQRT
USE YOMVAR   , ONLY : NBGVECS  ,MBGVEC   ,NOANEF    ,&
            &NPCKFANE ,NEXPBANE ,LTWBGV   ,LWRIBVEC ,&
            &LBGTRUNC ,LBGM     ,LBGOBS
USE YOMJG    , ONLY : LSUBFG    ,NOFCEF   ,&
            &NPCKFFCE ,NEXPBFCE
USE YOMGEM   , ONLY : NLOEN    ,NGPTOT
USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,NSLBR
USE YOMFCEB  , ONLY : NLENFCEB ,NFCEBVO  ,NFCEBQ   ,FCEBUF   ,NSTAFCEB
USE YOMANEB  , ONLY : NLENANEB ,NANEBQ   ,NANEBVO  ,ANEBUF   ,NSTAANEB
USE YOMMP    , ONLY : NOUTTYPE
USE YOMIO    , ONLY : LPPTSF
USE YOMVRTL  , ONLY : L131TL
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE


REAL_B :: zchi(NVADIM),zane(NPROMA,NOANEF),zfce(NPROMA,NOFCEF)
REAL_B :: zmult(NVADIM)

type (distributed_vector) :: zchi_dv

!     LOCAL INTEGER SCALARS
INTEGER_M :: idum, iendc, iendrow, ilon, imaxrecs, IOUTTYPE,&
             &ipct, ireads, irof, istc, istrow, ji, jjpct, &
             &jk, jkglo, jlat, jlev, jlon, jn

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL131TL, llfdbop, LLOBS, LLPPTSF

!     LOCAL REAL SCALARS
REAL_B :: zdum, zrnbg


INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE


!              1. Randomization Estimate
!              -------------------------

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

  zmult(:)=scalp(:)
  do ji=1,NVADIM
    if (zmult(ji) /= _ZERO_) then
      zmult(ji) = _ONE_/sqrt(zmult(ji))
    endif
  enddo

!--- Take Bg to Fourier space.
  IF(.NOT.(LBGM .OR. LTRAJGP)) call STEPO('BE0000000')

!--- loop over random vectors
  call allocate_vector (zchi_dv,NVADIM)

  LL131TL=L131TL
  LLOBS=LOBS
  L131TL=.FALSE.
  LOBS=.FALSE.
  do jn=1,NBGVECS
    MBGVEC = jn

!--- generate random vector in 'chi' space

    CALL SETRAN (jn)
    call gasdev (zchi,NVADIM)
    zchi(:) = zmult(:)*zchi(:)

!--- transform to model variable space

    LSUBFG = .false.
    zchi_dv = zchi(:)
    call CHAVARIN (zchi_dv)
    LSUBFG = .true.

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

  call deallocate_vector (zchi_dv)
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

IF(NBGVECS == 0.OR. (LBGOBS .AND. .NOT.LBGM)) THEN
  if (LMESSP) then

    ipct=1
    do jkglo=1,NGPTOT,NPROMA
      istc=1
      iendc=min(NPROMA,NGPTOT-jkglo+1)
      call SC2RDG (NPROMA,ipct,NOFCEF,IDUM,NDGSA,FCEBUF,&
       &NLENFCEB,NSTAFCEB(ipct),jkglo,&
       &.FALSE.,istc,iendc,NPCKFFCE,NEXPBFCE,zfce)

      IF(LBGOBS) THEN
        call SC2RDG (NPROMA,ipct,NOANEF,IDUM,NDGSA,ANEBUF,&
         &NLENANEB,NSTAANEB(ipct),jkglo,&
         &.FALSE.,istc,iendc,NPCKFANE,NEXPBANE,zane)

      ELSE
        zane(istc:iendc,:) = _ZERO_
      ENDIF

      do jk=istc,iendc
        do jlev=1,NFLEVG
          zane(jk,jlev+NANEBVO) = zfce(jk,jlev+NFCEBVO)**2
          zane(jk,jlev+NANEBQ ) = zfce(jk,jlev+NFCEBQ )**2
        enddo
      enddo

      call SC2WRG (NPROMA,ipct,NOANEF,IDUM,NDGSA,ANEBUF,&
       &NLENANEB,NSTAANEB(ipct),jkglo,&
       &.FALSE.,istc,iendc,NPCKFANE,NEXPBANE,zane)
    enddo

  else

    do jjpct=NDGSA,NSLBR
      if (NSLBCT(3,jjpct) == 1) then
        istrow  = max(1,NSLBCT(1,jjpct))
        iendrow = min(NDGL,NSLBCT(2,jjpct))
        ipct    = jjpct
        istc    = NCIST(istrow)
        iendc   = NCIEND(iendrow)
        call SC2RDG (NPROMA,ipct,NOFCEF,IDUM,NDGSA,FCEBUF,&
         &NLENFCEB,NSTAFCEB(ipct),1,.FALSE.,&
         &istc,iendc,NPCKFFCE,NEXPBFCE,zfce)
        IF(LBGOBS) THEN
          call SC2RDG (NPROMA,ipct,NOANEF,IDUM,NDGSA,ANEBUF,&
           &NLENANEB,NSTAANEB(ipct),1,.FALSE.,&
           &istc,iendc,NPCKFANE,NEXPBANE,zane)
        ENDIF

        do jlat=istrow,iendrow
          ilon=NLOEN(jlat)
          irof=NSTABUF(jlat)
          do jlon=1,ilon
            irof = irof+1
            if(.NOT.LBGOBS) zane(irof,:) = _ZERO_
            do jlev=1,NFLEVG
              zane(irof,jlev+NANEBVO) =zfce(irof,jlev+NFCEBVO)**2
              zane(irof,jlev+NANEBQ ) =zfce(irof,jlev+NFCEBQ )**2
            enddo
          enddo

          zane(NSTABUF(jlat)       ,:) =zane(NSTABUF(jlat)+ilon,:)
          zane(NSTABUF(jlat)+ilon+1,:) =zane(NSTABUF(jlat)+   1,:)
          zane(NSTABUF(jlat)+ilon+2,:) =zane(NSTABUF(jlat)+   2,:)
        enddo
        call SC2WRG (NPROMA,ipct,NOANEF,IDUM,NDGSA,ANEBUF,&
         &NLENANEB,NSTAANEB(ipct),1,&
         &.FALSE.,istc,iendc,NPCKFANE,NEXPBANE,zane)
      endif
    enddo

  endif

!--- Estimate variances for variables implicit in Jb

  call ESTSIGA ('bg')
ENDIF

!--- filter to reduce the random noise.

if (LBGTRUNC) call FLTBGERR

return
end
