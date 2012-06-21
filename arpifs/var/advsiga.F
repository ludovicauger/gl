      subroutine advsiga

!*** *ADVSIGA*

!   Purpose.
!   --------
!      To advect the standard deviations of analysis error for vorticity

!   Interface.
!   ----------

!      CALL ADVSIGA

!   Externals.
!   ----------

!      CNT3 SPEREESM REESPESM SC2RDG SC2WRG MIO routines

!   Reference.
!   ----------

!   Author.
!   -------
!      Mike Fisher *ECMWF*

!   Modifications.
!   --------------
!      Original   97-04-28
!      M.Hamrud   98-06-02 Changed forced by change of reespe/speree
!      Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        - removal of argument .FALSE. in 'CALL SPEREESM'.

!-----------------------------------------------------------------------


      USE YOMCT0   , ONLY : NPOSTS   ,NHISTS   ,NSTOP    ,LMESSP
     &                     ,LFDBOP
      USE YOMCT1   , ONLY : N1POS    ,N1HIS
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NFLEVG   ,
     &            NPROMA   ,NFLSUR
      USE YOMSP    , ONLY : SPSV
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NGPTOT   ,NBDYSZ
      USE YOMVAR   , ONLY : NOANEF   ,NIOANE   ,NPCKFANE ,NEXPBANE ,
     &            NFGFCLEN ,LIOANE
      USE YOMJG    , ONLY : LIOFCE   ,NIOFCE
      USE YOMDYN   , ONLY : TSTEP
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMANEB  , ONLY : NLENANEB ,NANEBVO  ,ANEBUF   ,NSTAANEB

      implicit logical (l)

      REAL zane(NPROMA,NOANEF)
      REAL, ALLOCATABLE :: zreel(:,:)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE


      if (LIOANE) then
        imaxrecs=NDGEN-NDGSA+1
        ireads=0
        idum=1
        call MIOBUFR (NIOANE,idum,zdum,zdum,idum)
        call MIOSREC (NIOANE,ireads,0,imaxrexcs,0,0)
      endif

      IF(LIOFCE) THEN
        imaxrecs=NDGEN-NDGSA+1
        ireads=0
        idum=1
        call MIOBUFR (NIOFCE,idum,zdum,zdum,idum)
        call MIOSREC (NIOFCE,ireads,0,imaxrecs,0,0)
      endif

!--- copy vorticity analysis errors into zreel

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
            do jlev=1,NFLEVG
              zreel(jk+jkglo-1,jlev) = zane(jk,jlev+NANEBVO)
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
                do jlev=1,NFLEVG
                  zreel(jlon+NSTAGP(jlat),jlev) =
     &                                        zane(irof,jlev+NANEBVO)
                enddo
              enddo
            enddo
          endif
        enddo SHMEM_LOOP_1

      endif

!--- transform vorticity errors to spectral coefficients

      if (LMESSP) then
        call REESPEDM (NFLSUR,NFLEVG,SPSV,zreel)
      else
        call REESPESM (NFLSUR,NFLEVG,SPSV,zreel)
      endif
!--- advect vorticity errors as a passive tracer

      i1pos=N1POS
      i1his=N1HIS
      llfdbop=LFDBOP
      iposts0=NPOSTS(0)
      iposts1=NPOSTS(1)
      ihists0=NHISTS(0)
      ihists1=NHISTS(1)
      istop  =NSTOP

      N1POS=0
      N1HIS=0
      LFDBOP =.false.
      NPOSTS(0)=0
      NPOSTS(1)=1000000
      NHISTS(0)=0
      NHISTS(1)=1000000
      NSTOP    =(3600*NFGFCLEN)/TSTEP

      call CNT3

      N1POS=i1pos
      N1HIS=i1his
      LFDBOP   =llfdbop
      NPOSTS(0)=iposts0
      NPOSTS(1)=iposts1
      NHISTS(0)=ihists0
      NHISTS(1)=ihists1
      NSTOP    =istop

!--- transform advected errors back to gridpoint values

      if (LMESSP) then
        call SPEREESM (NFLSUR,NFLEVG,SPSV,zreel)
      else
        call SPEREESM (NFLSUR,NFLEVG,SPSV,zreel)
      endif

!--- copy advected errors back into the analysis error buffer

      if (LMESSP) then

        ipct=1
        MESSP_LOOP_2 : do jkglo=1,NGPTOT,NPROMA
          istc=1
          iendc=min(NPROMA,NGPTOT-jkglo+1)
          call SC2RDG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                 NLENANEB,NSTAANEB(ipct),jkglo,LIOANE,
     &                 istc,iendc,NPCKFANE,NEXPBANE,zane)

          do jk=istc,iendc
!OCL NOVREC
            do jlev=1,NFLEVG
              zane(jk,jlev+NANEBVO) = zreel(jk+jkglo-1,jlev)
            enddo
          enddo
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

            do jlat=istrow,iendrow
              ilon=NLOEN(jlat)
              irof=NSTABUF(jlat)
              do jlon=1,ilon
                irof = irof+1
!OCL NOVREC
                do jlev=1,NFLEVG
                  zane(irof,jlev+NANEBVO) =
     &                         zreel(jlon+NSTAGP(jlat),jlev)
                enddo
              enddo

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
