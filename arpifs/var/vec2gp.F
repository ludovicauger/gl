      subroutine vec2gp (cdconf,kstrowl,kendrowl,knumb,kstglo,
     &                   pu,pv,pt,pq,pvor,psp)

!*** *VEC2GP*

!   Purpose.
!   --------
!      To transform a control vector to grid point space and accumulate
!      sums of squares of gridpoint values

!   Interface.
!   ----------

!      CALL VEC2GP

!   Explicit Arguments:
!                     cdconf   - 'A' => add squares of gridpoint values
!                                'B' => subtract squares of point values
!                     kstrowl  - first latitude of computations
!                     kendrowl - first latitude of computations
!                     knumb    - number of values in buffer
!                     kstglo   - indexing for buffer: global start
!                     pu       - gridpoint values of zonal wind
!                     pv       - gridpoint values of meridional wind
!                     pt       - gridpoint values of temperature
!                     pq       - gridpoint values of relative humidity
!                     pvor     - gridpoint values of vorticity
!                     psp      - gridpoint values of LNSP

!   Implicit Arguments:
!                     anebuf   - gridpoint buffer for analysis errors

!   Externals.
!   ----------

!   Reference.
!   ----------
!      RD Tech Memo 220.

!   Author.
!   -------
!      Mike Fisher *ECMWF*

!   Modifications.
!   --------------
!      Original:     95/11/95
!      M. Fisher:    96/03/25 - Moved under STEPO
!      M. Fisher:    96/07/09 - Included vorticity

!-----------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NPROMA
      USE YOMCT0   , ONLY : LMESSP
      USE YOMVAR   , ONLY : NOANEF   ,NIOANE   ,NPCKFANE ,NEXPBANE ,
     &            LIOANE
      USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,NCIST    ,NCIEND   ,
     &            NLATPBF
      USE YOMANEB  , ONLY : NLENANEB ,NANEBU   ,NANEBV   ,NANEBZ   ,
     &            NANEBQ   ,NANEBT   ,NANEBVO  ,NANEBSP  ,ANEBUF   ,
     &            NSTAANEB

      implicit logical (l)


!--- arguments

      CHARACTER*1, INTENT(IN) :: cdconf
      INTEGER, INTENT(IN) :: kstrowl,kendrowl,knumb,kstglo
      REAL, INTENT(IN), DIMENSION(NPROMA,NFLEVG) :: pu,pv,pt,pq,pvor
      REAL, INTENT(IN), DIMENSION(NPROMA)        :: psp

!--- locals

      REAL, DIMENSION(NPROMA,NFLEVG) :: zgeop
      REAL,TARGET  :: zane   (NPROMA,NOANEF)
      REAL,POINTER :: zaneu  (:,:)
      REAL,POINTER :: zanev  (:,:)
      REAL,POINTER :: zanez  (:,:)
      REAL,POINTER :: zaneq  (:,:)
      REAL,POINTER :: zanet  (:,:)
      REAL,POINTER :: zanevor(:,:)
      REAL,POINTER :: zanesp (:)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

!--- point pointers at zane

      zaneu  => zane(:,NANEBU +1 : NANEBU +NFLEVG)
      zanev  => zane(:,NANEBV +1 : NANEBV +NFLEVG)
      zanez  => zane(:,NANEBZ +1 : NANEBZ +NFLEVG)
      zaneq  => zane(:,NANEBQ +1 : NANEBQ +NFLEVG)
      zanet  => zane(:,NANEBT +1 : NANEBT +NFLEVG)
      zanevor=> zane(:,NANEBVO+1 : NANEBVO+NFLEVG)
      zanesp => zane(:,NANEBSP+1)

!--- decide whether to add or subtract squares

      if (cdconf.eq.'A') then
        zsign =  1.0
      else
        zsign = -1.0
      endif

!--- read buffer

      if (lmessp) then
        ist   = 1
        iend  = knumb
        istc  = 1
        iendc = knumb
        ipct  = 1
      else
        ist   = NDIST(kstrowl)
        iend  = NDIEND(kendrowl)
        istc  = NCIST(kstrowl)
        iendc = NCIEND(kendrowl)
        ipct  = NLATPBF(kstrowl)
      endif

      call SC2RDG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &             NLENANEB,NSTAANEB(ipct)+(kstglo-1)*NOANEF,
     &             LIOANE,istc,iendc,NPCKFANE,NEXPBANE,zane)

!--- calculate linearized geopotential

      call SIGAM (NPROMA,1,zgeop(ist,1),pt(ist,1),psp(ist),1+iend-ist)

!--- accumulate

      do jlev=1,NFLEVG
!OCL NOVREC
        do jrof=ist,iend
          zaneu  (jrof,jlev) = zaneu(jrof,jlev)
     &                        +zsign*pu(jrof,jlev)**2
          zanev  (jrof,jlev) = zanev(jrof,jlev)
     &                        +zsign*pv(jrof,jlev)**2
          zanet  (jrof,jlev) = zanet(jrof,jlev)
     &                        +zsign*pt(jrof,jlev)**2
          zanez  (jrof,jlev) = zanez(jrof,jlev)
     &                        +zsign*zgeop(jrof,jlev)**2
          zaneq  (jrof,jlev) = zaneq(jrof,jlev)
     &                        +zsign*pq(jrof,jlev)**2
          zanevor(jrof,jlev) = zanevor(jrof,jlev)
     &                        +zsign*pvor(jrof,jlev)**2
        enddo
      enddo

!OCL NOVREC
      do jrof=ist,iend
        zanesp(jrof) = zanesp(jrof) + zsign*psp(jrof)**2
      enddo

!--- write buffer

      call SC2WRG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &             NLENANEB,NSTAANEB(ipct)+(kstglo-1)*NOANEF,
     &             LIOANE,istc,iendc,NPCKFANE,NEXPBANE,zane)

      return
      end
