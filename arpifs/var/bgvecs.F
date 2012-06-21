      subroutine bgvecs

!*** *BGVECS* - Random backgound vectors.

!   Purpose.
!   --------

!      To estimate variances of background error.
!      If NBGVECS.gt.0 then a random sample of vectors is generated
!      drawn from the same distribution as the background errors. The
!      variances of the sample are estimates of variances of the
!      population. If NBGVECS.eq.0 then the variances are simply copied
!      from the background error buffer FCEBUF.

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

!-----------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NFLEVG   ,
     &            NPROMA
      USE YOMCT0   , ONLY : LFDBOP   ,LMESSP
      USE YOMCVA   , ONLY : NVADIM   ,SCALP    ,SCALPSQRT
      USE YOMVAR   , ONLY : CFNSIGB  ,NBGVECS  ,MBGVEC   ,NOANEF   ,
     &            NIOANE   ,NPCKFANE ,NEXPBANE ,LTWBGV   ,LWRIBVEC ,
     &            LWRISIGB ,LIOANE
      USE YOMJG    , ONLY : LIOFCE   ,LSUBFG   ,NIOFCE   ,NOFCEF   ,
     &            NPCKFFCE ,NEXPBFCE
      USE YOMGEM   , ONLY : NLOEN    ,NGPTOT
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMFCEB  , ONLY : NLENFCEB ,NFCEBVO  ,NFCEBQ   ,FCEBUF   ,
     &            NSTAFCEB
      USE YOMANEB  , ONLY : NLENANEB ,NANEBQ   ,NANEBVO  ,ANEBUF   ,
     &            NSTAANEB

      implicit logical (l)

      real zchi(NVADIM),zane(NPROMA,NOANEF),zfce(NPROMA,NOFCEF)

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

      if (NBGVECS.gt.0) call setran

!--- loop over random vectors

      do jn=1,NBGVECS
        MBGVEC = jn

!--- generate random vector in 'chi' space

        call gasdev (zchi,NVADIM)

        do ji=1,NVADIM
          if (scalp(ji).eq.0.) then
            zchi(ji) = 0.
          else
            zchi(ji) = zchi(ji)/scalpsqrt(ji)
          endif
        enddo

!--- transform to model variable space

        call CAIN (NVADIM,zchi)

        LSUBFG = .false.
        call CHAVARIN
        LSUBFG = .true.

!--- transform to grid space and accumulate

        call STEPO ('0AA00A000')

!--- write out vector

        if (LWRIBVEC) then
          LTWBGV = .true.
          llfdbop = LFDBOP
          LFDBOP = .false.
          call wrmlpp ('?')
          LTWBGV = .false.
          LFDBOP = llfdbop
        endif

      enddo

!--- If NBGVECS.eq.0, calculate variances from those in FCEBUF

      if (NBGVECS.eq.0) then
        if (LMESSP) then

          ipct=1
          do jkglo=1,NGPTOT,NPROMA
            istc=1 
            iendc=min(NPROMA,NGPTOT-jkglo+1)
            call SC2RDG (NPROMA,ipct,NOFCEF,NIOFCE,NDGSA,FCEBUF,
     &                   NLENFCEB,NSTAFCEB(ipct)+(jkglo-1)*NOFCEF,
     &                   LIOFCE,istc,iendc,NPCKFFCE,NEXPBFCE,zfce)

            zane(istc:iendc,:) = 0.

            do jk=istc,iendc
              do jlev=1,NFLEVG
                zane(jk,jlev+NANEBVO) = zfce(jk,jlev+NFCEBVO)**2
                zane(jk,jlev+NANEBQ ) = zfce(jk,jlev+NFCEBQ )**2
              enddo
            enddo

            call SC2WRG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                   NLENANEB,NSTAANEB(ipct)+(jkglo-1)*NOANEF,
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
     &                     NLENFCEB,NSTAFCEB(ipct),LIOFCE,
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
     &                     NLENANEB,NSTAANEB(ipct),
     &                     LIOANE,istc,iendc,NPCKFANE,NEXPBANE,zane)
            endif
          enddo

        endif

!--- If NBGVECS.ne.0, divide sum of squares by the number of vectors

      else
        zrnbg = 1./real(NBGVECS)
        call scaleae (zrnbg)
      endif

!--- write out standard deviations of background error

      if (LWRISIGB .and. .not.LFDBOP)  call writesd (CFNSIGB,'eb')

      return
      end
