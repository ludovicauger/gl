      SUBROUTINE FLTBGERR

!*** *FLTBGERR*

!   Purpose.
!   --------
!      To apply a spectral filter to the standard deviations of
!      background error. This removes much of the random noise produced
!      by the randomization method.

!   Interface.
!   ----------

!      CALL ADVSIGA

!   Externals.
!   ----------

!      MIO routines  SC2RDG SC2WRG

!   Reference.
!   ----------

!   Author.
!   -------
!      Mike Fisher *ECMWF*

!   Modifications.
!   --------------
!      Original   97-05-19
!      M.Hamrud   98-06-02 Changed forced by change of reespe/speree
!      Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of argument .FALSE. in 'CALL SPEREESM/DM'.
!-----------------------------------------------------------------------


      USE YOMCT0   , ONLY : LMESSP
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NPROMA   ,
     &            NSMAX    ,NSPEC2   ,NUMP
      USE YOMLAP   , ONLY : NASM0    ,MYMS
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NGPTOT   ,NBDYSZ
      USE YOMCST   , ONLY : RPI
      USE YOMVAR   , ONLY : NOANEF   ,NIOANE   ,NPCKFANE ,NEXPBANE ,
     &            NBGTRUNC ,LIOANE
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMANEB  , ONLY : NLENANEB ,ANEBUF   ,NSTAANEB ,NANEBRAD ,
     &            NANEBRH2 ,NANEBU10 ,NANEBV10 ,NANEBT2  ,NANERADS

      IMPLICIT NONE

      REAL zane(NPROMA,NOANEF),zspec(NOANEF,NSPEC2)
      REAL, ALLOCATABLE :: zreel(:,:)
      INTEGER ibl,idum,iendc,iendrow,ilon,im,imaxrecs
     &       ,inm,ipct,ireads,irof,istc,istrow
     &       ,j,jir,jjpct,jk,jkglo,jlat,jlon,jmloc,jn
      REAL zdum,zfilt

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

!--- copy analysis errors into zreel

      ALLOCATE (zreel(NBDYSZ,NOANEF))
      if (LMESSP) then
        ipct=1
        MESSP_LOOP_1 : do jkglo=1,NGPTOT,NPROMA
          istc=1
          iendc=min(NPROMA,NGPTOT-jkglo+1)
          call SC2RDG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                 NLENANEB,NSTAANEB(ipct),jkglo,LIOANE,
     &                 istc,iendc,NPCKFANE,NEXPBANE,zane)

          do jk=istc,iendc
!OCL NOVREC
            do j=1,NOANEF
              zreel(jk+jkglo-1,j) = zane(jk,j)
            enddo
          enddo
        enddo MESSP_LOOP_1

      else

        SHMEM_LOOP_1 : do jjpct=NDGSA,NSLBR
          if (NSLBCT(3,jjpct).eq.1) then
            istrow  = max(1,NSLBCT(1,jjpct))
            iendrow = min(NDGL,NSLBCT(2,jjpct))
            ipct    = jjpct
            istc    = NCIST(istrow)
            iendc   = NCIEND(iendrow)
            call SC2RDG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                   NLENANEB,NSTAANEB(ipct),1,LIOANE,
     &                   istc,iendc,NPCKFANE,NEXPBANE,zane)

            do jlat=istrow,iendrow
              ilon=NLOEN(jlat)
              irof=NSTABUF(jlat)
              do jlon=1,ilon
                irof = irof+1
!OCL NOVREC
                do j=1,NOANEF
                  zreel(jlon+NSTAGP(jlat),j) = zane(irof,j)
                enddo
              enddo
            enddo
          endif
        enddo SHMEM_LOOP_1

      endif

!--- filter

      zspec(:,:) = 0.0   ! Protection for NPRGPEW > 1
      if (LMESSP) then
        call REESPEDM (NOANEF,NOANEF,zspec,zreel)
      else
        call REESPESM (NOANEF,NOANEF,zspec,zreel)
      endif

      DO jmloc=1,NUMP
        im=MYMS(jmloc)
        do jir=0,MIN(1,im)
          do jn=im,NSMAX
            zfilt = cos(0.5*RPI*REAL(MIN(jn,NBGTRUNC))/REAL(NBGTRUNC))**
     &       2
            inm  = NASM0(im)+(jn-im)*2+jir
            zspec(:,inm) = zspec(:,inm) * zfilt
          enddo
        enddo
      enddo

      if (LMESSP) then
        call SPEREEDM (NOANEF,NOANEF,zspec,zreel)
      else
        call SPEREESM (NOANEF,NOANEF,zspec,zreel)
      endif

!--- copy errors back into the analysis error buffer

      if (LMESSP) then

        ipct=1
        MESSP_LOOP_2 : do jkglo=1,NGPTOT,NPROMA
          istc=1
          iendc=min(NPROMA,NGPTOT-jkglo+1)
          call SC2RDG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                 NLENANEB,NSTAANEB(ipct),jkglo,LIOANE,
     &                 istc,iendc,NPCKFANE,NEXPBANE,zane)

          DO j=1,NOANEF
            IF(j.GE.NANEBRAD+1 .AND. j.LE.NANEBRAD+NANERADS) CYCLE
            IF(ANY(j-1.eq.(/NANEBRH2,NANEBU10,NANEBV10,NANEBT2/))) CYCLE
            DO jk=istc,iendc
              zane(jk,j) = zreel(jk+jkglo-1,j)
            ENDDO
          ENDDO
          call SC2WRG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                 NLENANEB,NSTAANEB(ipct),jkglo,LIOANE,
     &                 istc,iendc,NPCKFANE,NEXPBANE,zane)
        enddo MESSP_LOOP_2

      else

        SHMEM_LOOP_2 : do jjpct=NDGSA,NSLBR
          if (NSLBCT(3,jjpct).eq.1) then
            istrow  = max(1,NSLBCT(1,jjpct))
            iendrow = min(NDGL,NSLBCT(2,jjpct))
            ipct    = jjpct
            istc    = NCIST(istrow)
            iendc   = NCIEND(iendrow)
            call SC2RDG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                   NLENANEB,NSTAANEB(ipct),1,LIOANE,
     &                   istc,iendc,NPCKFANE,NEXPBANE,zane)

            DO jlat=istrow,iendrow
              ilon=NLOEN(jlat)
              irof=NSTABUF(jlat)
              DO jlon=1,ilon
                irof = irof+1
                DO j=1,NOANEF
                  IF(j.GE.NANEBRAD+1 .AND. j.LE.NANEBRAD+NANERADS) CYCLE
                  IF(ANY(j+1.eq.(/NANEBRH2,NANEBU10,NANEBV10
     &                           ,NANEBT2/))) CYCLE
                  zane(irof,j) = zreel(jlon+NSTAGP(jlat),j)
                ENDDO
              ENDDO

              zane(NSTABUF(jlat)       ,:) = zane(NSTABUF(jlat)+ilon,:)
              zane(NSTABUF(jlat)+ilon+1,:) = zane(NSTABUF(jlat)+   1,:)
              zane(NSTABUF(jlat)+ilon+2,:) = zane(NSTABUF(jlat)+   2,:)
            enddo
            call SC2WRG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                   NLENANEB,NSTAANEB(ipct),1,LIOANE,
     &                   istc,iendc,NPCKFANE,NEXPBANE,zane)
          endif
        enddo SHMEM_LOOP_2

      endif

      DEALLOCATE (zreel)

      return
      end
