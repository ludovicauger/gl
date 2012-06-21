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
!     E. Andersson 98-06-22 : Radiance and tcw Bg errors.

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
     &            NANEBQ   ,NANEBT   ,NANEBVO  ,NANEBO3  ,NANEBSP  ,
     &            NANEVARS ,ANEBUF   ,NSTAANEB
      USE YOMFCEB  , ONLY : NLENFCEB ,FCEBUF   ,NSTAFCEB
      USE YOMLUN   , ONLY : NULERR
      USE YOMGC    , ONLY : GEMU     ,GM

      IMPLICIT NONE

      REAL zane(NPROMA,NOANEF),zfce(NPROMA,NOFCEF)
      CHARACTER*2 CDTYPE
      INTEGER, PARAMETER :: JPVARS=8
      INTEGER ioff_l(JPVARS)
      INTEGER imaxrecs,ireads,idum,imaxrexcs,ipct,istc,iendc
     &       ,ioff,istrow,iendrow,ilon,irof
     &       ,jkglo,jk,jvar,jlev,jjpct,jlat,jlon
      REAL zgrow,zdt,zreduc,zdum

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE
      ioff_l=(/NANEBU,NANEBV,NANEBZ,NANEBSP
     &        ,NANEBT,NANEBVO,NANEBQ,NANEBO3/)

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

          do jvar=1,JPVARS
            ioff=ioff_l(jvar)
            do jlev=1,NFLEVG
              do jk=istc,iendc
                if (ioff.eq.NANEBU .or. ioff.eq.NANEBV) then
                  zane(jk,jlev+ioff) = zane(jk,jlev+NANEBVO)
     &                                *( GM(jkglo-1+jk)
     &                                  *FCEMN(jlev,NFCEMU)
     &                                  /FCEMN(jlev,NFCEMVO) )**2
                else if (ioff.eq.NANEBZ) then
                  zane(jk,jlev+ioff) =
     &               0.20*(zreduc*FCEMN(jlev,NFCEMZ))**2
     &              +0.80*2.*zane(jk,jlev+NANEBVO)
     &                      *( GEMU(jkglo-1+jk)
     &                        *FCEMN(jlev,NFCEMZ)
     &                        /FCEMN(jlev,NFCEMVO) )**2
                else if (ioff.eq.NANEBT) then
                  zane(jk,jlev+ioff) =
     &               0.20*(zreduc*FCEMN(jlev,NFCEMT))**2
     &              +0.80*2.*zane(jk,jlev+NANEBVO)
     &                      *( GEMU(jkglo-1+jk)
     &                        *FCEMN(jlev,NFCEMT)
     &                        /FCEMN(jlev,NFCEMVO) )**2
                else if (ioff.eq.NANEBVO) then
                  continue
                else if (ioff.eq.NANEBQ) then
                  continue
                else if (ioff.eq.NANEBO3) then
! Something is needed here if we are going to cycle O3-errors sensibly
! in the case of NBGVECS=0. (=not randomization).
! The zane computed here should reflect total o3 (bal+unbal), to be inflated
! in estsig, and then used in BGQC-checks in subsequent screening.
                  continue
                else
                  continue
                endif
              enddo
            enddo
            if (ioff.eq.NANEBSP) then
              do jk=istc,iendc
                zane(jk,1+ioff)=zane(jk,NFLEVG+NANEBZ)
     &                         *(FCEMNP/FCEMN(NFLEVG,NFCEMZ))**2
              enddo
            endif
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
              do jvar=1,JPVARS
                ioff=ioff_l(jvar)
                do jlev=1,NFLEVG
                  do jlon=1,ilon
                    irof = NSTABUF(jlat)+jlon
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
                    else if (ioff.eq.NANEBO3) then
                      continue
                    else
                      continue
                    endif
                  enddo
                enddo
                if (ioff.eq.NANEBSP) then
                  do jlon=1,ilon
                    irof = NSTABUF(jlat)+jlon
                    zane(irof,1+ioff)=zane(irof,NFLEVG+NANEBZ)
     &                         *(FCEMNP/FCEMN(NFLEVG,NFCEMZ))**2
                  enddo
                endif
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
