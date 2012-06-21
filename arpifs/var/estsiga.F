      subroutine estsiga (cdtype)

!*** *ESTSIGA*

!   Purpose.
!   --------
!      To estimate the standard deviations of background or analysis
!      error for those variable which are not explicit in Jb.

!   Interface.
!   ----------

!      CALL ESTSIGA (CDTYPE)
!      CHARACTER*2 CDTYPE

!          CDTYPE == 'an'   ==> calculate analysis errors
!          CDTYPE == 'bg'   ==> calculate background errors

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
!      Original   97-02-24

!-----------------------------------------------------------------------


      USE YOMCT0   , ONLY : LMESSP
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NFLEVG   ,
     &            NPROMA
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NGPTOT
      USE YOMVAR   , ONLY : NOANEF   ,NIOANE   ,NPCKFANE ,NEXPBANE ,
     &            NFGFCLEN ,LIOANE
      USE YOMJG    , ONLY : LIOFCE   ,NFCEMVO  ,NFCEMU   ,NFCEMZ   ,
     &            NFCEMT   ,FCEMN    ,NIOFCE   ,NOFCEF   ,NPCKFFCE ,
     &            NEXPBFCE ,FCEMNP
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMANEB  , ONLY : NLENANEB ,NANEBU   ,NANEBV   ,NANEBZ   ,
     &            NANEBQ   ,NANEBT   ,NANEBVO  ,NANEBSP  ,NANEVARS ,
     &            ANEBUF   ,NSTAANEB
      USE YOMFCEB  , ONLY : NLENFCEB ,FCEBUF   ,NSTAFCEB
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGC    , ONLY : GEMU     ,GM

      implicit logical (l)

      REAL zane(NPROMA,NOANEF),zfce(NPROMA,NOFCEF)
      CHARACTER*2 CDTYPE

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

!--- zgrow   = error growth rate time constant (per day) and
!--- zdt     = time between analysis cycles (days)

      zgrow     =  0.4
      zdt       =  NFGFCLEN/24.0

      if (CDTYPE.eq.'an') then
        zreduc = exp(-zgrow*zdt)
      else
        zreduc = 1.
      endif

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

!--- calculate standard deviations of analysis error

      if (LMESSP) then

        ipct=1
        MESSP_LOOP : do jkglo=1,NGPTOT,NPROMA
          istc=1
          iendc=min(NPROMA,NGPTOT-jkglo+1)
          call SC2RDG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                 NLENANEB,NSTAANEB(ipct),jkglo,LIOANE,
     &                 istc,iendc,NPCKFANE,NEXPBANE,zane)
          istc=1
          iendc=min(NPROMA,NGPTOT-jkglo+1)
          call SC2RDG (NPROMA,ipct,NOFCEF,NIOFCE,NDGSA,FCEBUF,
     &                 NLENFCEB,NSTAFCEB(ipct),jkglo,LIOFCE,
     &                 istc,iendc,NPCKFFCE,NEXPBFCE,zfce)

          do jk=istc,iendc
            do jvar=1,NANEVARS-1
!OCL NOVREC
              do jlev=1,NFLEVG
                ioff = (jvar-1)*NFLEVG
                if (ioff.eq.NANEBU .or. ioff.eq.NANEBV) then
                  zane(jk,jlev+ioff) = zane(jk,jlev+NANEBVO)
     &                                *( GM(jkglo-1+jk)
     &                                  *FCEMN(jlev,NFCEMU)
     &                                  /FCEMN(jlev,NFCEMVO) )**2
                else if (ioff.eq.NANEBZ) then
                  zane(jk,jlev+NANEBZ) =
     &               0.20*(zreduc*FCEMN(jlev,NFCEMZ))**2
     &              +0.80*2.*zane(jk,jlev+NANEBVO)
     &                      *( GEMU(jkglo-1+jk)
     &                        *FCEMN(jlev,NFCEMZ)
     &                        /FCEMN(jlev,NFCEMVO) )**2
                else if (ioff.eq.NANEBT) then
                  zane(jk,jlev+NANEBT) =
     &               0.20*(zreduc*FCEMN(jlev,NFCEMT))**2
     &              +0.80*2.*zane(jk,jlev+NANEBVO)
     &                      *( GEMU(jkglo-1+jk)
     &                        *FCEMN(jlev,NFCEMT)
     &                        /FCEMN(jlev,NFCEMVO) )**2
                else if (ioff.eq.NANEBVO) then
                  continue
                else if (ioff.eq.NANEBQ) then
                  continue
                else
                  write (NULOUT,*) 'ERROR: jvar.eq.',jvar,
     &                             ' in estsiga'
                  call ABOR1 ('ESTSIGA: unrecognized jvar')
                endif
              enddo
            enddo

            zane(jk,1+NANEBSP) = zane(jk,NFLEVG+NANEBZ)
     &                          *(FCEMNP/FCEMN(NFLEVG,NFCEMZ))**2
          enddo
          call SC2WRG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                 NLENANEB,NSTAANEB(ipct),jkglo,LIOANE,
     &                 istc,iendc,NPCKFANE,NEXPBANE,zane)
        enddo MESSP_LOOP

      else

        SHMEM_LOOP : do jjpct=NDGSA,NSLBR
          if (NSLBCT(3,jjpct).eq.1) then
            istrow  = max(1,NSLBCT(1,jjpct))
            iendrow = min(NDGL,NSLBCT(2,jjpct))
            ipct    = jjpct
            istc    = NCIST(istrow)
            iendc   = NCIEND(iendrow)
            call SC2RDG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                   NLENANEB,NSTAANEB(ipct),1,LIOANE,
     &                   istc,iendc,NPCKFANE,NEXPBANE,zane)
            istrow  = max(1,NSLBCT(1,jjpct))
            iendrow = min(NDGL,NSLBCT(2,jjpct))
            ipct    = jjpct
            istc    = NCIST(istrow)
            iendc   = NCIEND(iendrow)
            call SC2RDG (NPROMA,ipct,NOFCEF,NIOFCE,NDGSA,FCEBUF,
     &                   NLENFCEB,NSTAFCEB(ipct),1,LIOFCE,
     &                   istc,iendc,NPCKFFCE,NEXPBFCE,zfce)

            do jlat=istrow,iendrow
              ilon=NLOEN(jlat)
              irof=NSTABUF(jlat)
              do jlon=1,ilon
                irof = irof+1
                do jvar=1,NANEVARS-1
                  ioff = (jvar-1)*NFLEVG
!OCL NOVREC
                  do jlev=1,NFLEVG
                    if (ioff.eq.NANEBU .or. ioff.eq.NANEBV) then
                      zane(irof,jlev+ioff) = zane(irof,jlev+NANEBVO)
     &                               *( GM(jlon+NSTAGP(jlat))
     &                                 *FCEMN(jlev,NFCEMU)
     &                                 /FCEMN(jlev,NFCEMVO) )**2
                    else if (ioff.eq.NANEBZ) then
                      zane(irof,jlev+NANEBZ) =
     &                      0.20*(zreduc*FCEMN(jlev,NFCEMZ))**2
     &                     +0.80*2.*zane(irof,jlev+NANEBVO)
     &                             *( GEMU(jlon+NSTAGP(jlat))
     &                               *FCEMN(jlev,NFCEMZ)
     &                               /FCEMN(jlev,NFCEMVO) )**2
                    else if (ioff.eq.NANEBT) then
                      zane(irof,jlev+NANEBT) =
     &                     0.20*(zreduc*FCEMN(jlev,NFCEMT))**2
     &                    +0.80*2.*zane(irof,jlev+NANEBVO)
     &                            *( GEMU(jlon+NSTAGP(jlat))
     &                              *FCEMN(jlev,NFCEMT)
     &                              /FCEMN(jlev,NFCEMVO) )**2
                    else if (ioff.eq.NANEBVO) then
                      continue
                    else if (ioff.eq.NANEBQ) then
                      continue
                    else
                      write (NULOUT,*) 'ERROR: jvar.eq.',jvar,
     &                                 ' in estsiga'
                      call ABOR1 ('ESTSIGA: unrecognized jvar')
                    endif
                  enddo
                enddo

                zane(irof,1+NANEBSP) = zane(irof,NFLEVG+NANEBZ)
     &                                *(FCEMNP/FCEMN(NFLEVG,NFCEMZ))**2
              enddo
              zane(NSTABUF(jlat)       ,:) = zane(NSTABUF(jlat)+ilon,:)
              zane(NSTABUF(jlat)+ilon+1,:) = zane(NSTABUF(jlat)+   1,:)
              zane(NSTABUF(jlat)+ilon+2,:) = zane(NSTABUF(jlat)+   2,:)
            enddo
            call SC2WRG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                   NLENANEB,NSTAANEB(ipct),1,LIOANE,
     &                   istc,iendc,NPCKFANE,NEXPBANE,zane)
          endif
        enddo SHMEM_LOOP

      endif

      return
      end
