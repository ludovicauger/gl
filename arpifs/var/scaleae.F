      subroutine scaleae (pscale)

!*** *SCALEAE*

!   Purpose.
!   --------
!      To multiply the variances of background/analysis/forecast
!      error in yomaneb by 'pscale'.

!   Interface.
!   ----------

!      CALL SCALEAE (PSCALE)

!   Externals.
!   ----------
!      SC2RDG
!      SC2WRG

!   Reference.
!   ----------

!   Author.
!   -------
!      Mike Fisher *ECMWF*

!   Modifications.
!   --------------
!      Original   96-03-28
!      L. Isaksen 96-05-05  Adapted for Message Passing

!-----------------------------------------------------------------------


      USE YOMCT0   , ONLY : LMESSP
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NPROMA
      USE YOMGEM   , ONLY : NLOEN    ,NGPTOT
      USE YOMVAR   , ONLY : NOANEF   ,NIOANE   ,NPCKFANE ,NEXPBANE ,
     &            LIOANE
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMANEB  , ONLY : NLENANEB ,ANEBUF   ,NSTAANEB

      implicit logical (l)

      CHARACTER*16 clfile
      REAL zane(NPROMA,NOANEF)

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

      if (LMESSP) then

        do jkglo=1,NGPTOT,NPROMA
          ipct=1
          istc=1
          iendc=min(NPROMA,NGPTOT-jkglo+1)
          call SC2RDG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                 NLENANEB,NSTAANEB(ipct)+(jkglo-1)*NOANEF,llioane,
     &                 istc,iendc,NPCKFANE,NEXPBANE,zane)
          do jk=istc,iendc
            zane(jk,:)=pscale*zane(jk,:)
          enddo 
          call SC2WRG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                 NLENANEB,NSTAANEB(ipct)+(jkglo-1)*NOANEF,llioane,
     &                 istc,iendc,NPCKFANE,NEXPBANE,zane)
        enddo 

      else

        do jjpct=NDGSA,NSLBR
          if (NSLBCT(3,jjpct).eq.1) then
            istrow  = max(1,NSLBCT(1,jjpct))
            iendrow = min(NDGL,NSLBCT(2,jjpct))
            ipct    = jjpct
            istc    = NCIST(istrow)
            iendc   = NCIEND(iendrow)
            call SC2RDG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                   NLENANEB,NSTAANEB(ipct),llioane,
     &                   istc,iendc,NPCKFANE,NEXPBANE,zane)
            do jlat=istrow,iendrow
              ilon=NLOEN(jlat)
              irof=NSTABUF(jlat)
              do jlon=1,ilon
                irof = irof+1
                zane(irof,:) = pscale*zane(irof,:)
              enddo
              zane(NSTABUF(jlat)       ,:) = zane(NSTABUF(jlat)+ilon,:)
              zane(NSTABUF(jlat)+ilon+1,:) = zane(NSTABUF(jlat)+   1,:)
              zane(NSTABUF(jlat)+ilon+2,:) = zane(NSTABUF(jlat)+   2,:)
            enddo
            call SC2WRG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                   NLENANEB,NSTAANEB(ipct),llioane,
     &                   istc,iendc,NPCKFANE,NEXPBANE,zane)
          endif
        enddo

      endif

      return
      end
