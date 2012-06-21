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
!              CAIN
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


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NFLEVG   ,
     &            NPROMA
      USE YOMCT0   , ONLY : LFDBOP   ,LMESSP   ,LOBS
      USE YOMCVA   , ONLY : NVADIM   ,SCALP    ,SCALPSQRT
      USE YOMVAR   , ONLY : NBGVECS  ,MBGVEC   ,NOANEF   ,NIOANE   ,
     &            NPCKFANE ,NEXPBANE ,LTWBGV   ,LWRIBVEC ,LIOANE   ,
     &            LBGTRUNC ,LBGM
      USE YOMJG    , ONLY : LIOFCE   ,LSUBFG   ,NIOFCE   ,NOFCEF   ,
     &            NPCKFFCE ,NEXPBFCE
      USE YOMGEM   , ONLY : NLOEN    ,NGPTOT
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMFCEB  , ONLY : NLENFCEB ,NFCEBVO  ,NFCEBQ   ,FCEBUF   ,
     &            NSTAFCEB
      USE YOMANEB  , ONLY : NLENANEB ,NANEBQ   ,NANEBVO  ,ANEBUF   ,
     &            NSTAANEB
      USE YOMMP    , ONLY : NOUTTYPE
      USE YOMIO    , ONLY : LPPTSF
      USE YOMCAIN  , ONLY : CAIN
      USE YOMVRTL  , ONLY : L131TL
      USE YOM_DISTRIBUTED_VECTORS

      implicit logical (l)

      real zchi(NVADIM),zane(NPROMA,NOANEF),zfce(NPROMA,NOFCEF)
      real zmult(NVADIM)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

      if (LIOANE) then
        imaxrecs=NDGEN-NDGSA+1
        ireads=0
        idum=1
        call MIOBUFR (NIOANE,idum,zdum,zdum,idum)
        call MIOSREC (NIOANE,ireads,0,imaxrecs,0,0)
      endif

      if (LIOFCE) then
        imaxrecs=NDGEN-NDGSA+1
        ireads=0
        idum=1
        call MIOBUFR (NIOFCE,idum,zdum,zdum,idum)
        call MIOSREC (NIOFCE,ireads,0,imaxrecs,0,0)
      endif

!              1. Randomization Estimate
!              -------------------------

      IF (NBGVECS.gt.0) THEN
        CALL SETRAN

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
          if (zmult(ji).ne.0.) then
            zmult(ji) = 1./sqrt(zmult(ji))
          endif
        enddo

!--- Take bg to Fourier space.
        IF(.NOT.LBGM) call STEPO('BE0000000')

!--- loop over random vectors
        LL131TL=L131TL
        LLOBS=LOBS
        L131TL=.FALSE.
        LOBS=.FALSE.
        do jn=1,NBGVECS
          MBGVEC = jn

!--- generate random vector in 'chi' space

          call gasdev (zchi,NVADIM)
          zchi(:) = zmult(:)*zchi(:)

!--- transform to model variable space

          call CAIN (zchi)

          LSUBFG = .false.
          call CHAVARIN
          LSUBFG = .true.

!--- Integrate TL model
          IF(LBGM) call CNT3TL

!--- transform to grid space and accumulate variances
!--- radiance computation needs trajectory, so use TL routines.

          call STEPOTL('0AA00A000')

!--- write out vector

          if (LWRIBVEC) then
            call wrmlpp ('?')
            call PPFLUSH
            call PPCLOSE
          endif
        enddo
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

        zrnbg = 1./real(NBGVECS)
        call scaleae (zrnbg)

!-----------------------------------------------------------------------

!              2. Copy Explicit Variances from FCEBUF
!              --------------------------------------

      ELSE
        if (LMESSP) then

          ipct=1
          do jkglo=1,NGPTOT,NPROMA
            istc=1 
            iendc=min(NPROMA,NGPTOT-jkglo+1)
            call SC2RDG (NPROMA,ipct,NOFCEF,NIOFCE,NDGSA,FCEBUF,
     &                   NLENFCEB,NSTAFCEB(ipct),jkglo,
     &                   LIOFCE,istc,iendc,NPCKFFCE,NEXPBFCE,zfce)

            zane(istc:iendc,:) = 0.

            do jk=istc,iendc
              do jlev=1,NFLEVG
                zane(jk,jlev+NANEBVO) = zfce(jk,jlev+NFCEBVO)**2
                zane(jk,jlev+NANEBQ ) = zfce(jk,jlev+NFCEBQ )**2
              enddo
            enddo

            call SC2WRG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                   NLENANEB,NSTAANEB(ipct),jkglo,
     &                   LIOANE,istc,iendc,NPCKFANE,NEXPBANE,zane)
          enddo

        else

          do jjpct=NDGSA,NSLBR
            if (NSLBCT(3,jjpct).eq.1) then
              istrow  = max(1,NSLBCT(1,jjpct))
              iendrow = min(NDGL,NSLBCT(2,jjpct))
              ipct    = jjpct
              istc    = NCIST(istrow)
              iendc   = NCIEND(iendrow)
              call SC2RDG (NPROMA,ipct,NOFCEF,NIOFCE,NDGSA,FCEBUF,
     &                     NLENFCEB,NSTAFCEB(ipct),1,LIOFCE,
     &                     istc,iendc,NPCKFFCE,NEXPBFCE,zfce)

              do jlat=istrow,iendrow
                ilon=NLOEN(jlat)
                irof=NSTABUF(jlat)
                do jlon=1,ilon
                  irof = irof+1
                  zane(irof,:) = 0.
                  do jlev=1,NFLEVG
                    zane(irof,jlev+NANEBVO) =
     &                            zfce(irof,jlev+NFCEBVO)**2
                    zane(irof,jlev+NANEBQ ) =
     &                            zfce(irof,jlev+NFCEBQ )**2
                  enddo
                enddo

                zane(NSTABUF(jlat)       ,:) =zane(NSTABUF(jlat)+ilon,:)
                zane(NSTABUF(jlat)+ilon+1,:) =zane(NSTABUF(jlat)+   1,:)
                zane(NSTABUF(jlat)+ilon+2,:) =zane(NSTABUF(jlat)+   2,:)
              enddo
              call SC2WRG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                     NLENANEB,NSTAANEB(ipct),1,
     &                     LIOANE,istc,iendc,NPCKFANE,NEXPBANE,zane)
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
