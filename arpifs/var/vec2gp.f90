      subroutine vec2gp (cdconf,kstrowl,kendrowl,knumb,kstglo
     &                  ,pu ,pv ,pt ,pq ,pvor ,po3 ,psp
     &                  ,pu5,pv5,pt5,pq5,pvor5,po35,psp5,porog)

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
!                     po3      - gridpoint values of ozone
!                     psp      - gridpoint values of LNSP
!                     porog    - gridpoint values of orography
!                     pxx5     - gridpoint trajectory values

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
!      E. Andersson  98/06/04 - Radiance and tcw Bg Errors and BgQC

!-----------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NPROMA   ,LSPO3
      USE YOMCT0   , ONLY : LMESSP   ,LIOGPP
      USE YOMVAR   , ONLY : NOANEF   ,NIOANE   ,NPCKFANE ,NEXPBANE ,
     &            LIOANE   ,LBGOBS
      USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,NCIST    ,NCIEND   ,
     &            NLATPBF
      USE YOMANEB  , ONLY : NLENANEB ,NANEBU   ,NANEBV   ,NANEBZ   ,
     &            NANEBQ   ,NANEBT   ,NANEBVO  ,NANEBSP  ,ANEBUF   ,
     &            NSTAANEB ,NANEBRAD ,NANEBTCW ,NANEBO3  ,NANEBTO3 ,
     &            NANEBRH2 ,NANEBU10 ,NANEBV10 ,NANEBT2  ,NANERADS ,
     &            NANERADL
      USE YOMDPHY  , ONLY : NGP
      USE YOMDIMO  , ONLY : NMXTCHU
      USE PTRGP0   , ONLY : MTSLNU0  ,MFSNNU0  ,MQLINU0
      USE PTRGPD   , ONLY : MVFITM   ,MVFVEG   ,MVFZ0F
      USE YOMIOS   , ONLY : NIOGPP   ,NPCKFGP  ,NEXPBGP
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB

      IMPLICIT NONE

!--- arguments

      CHARACTER*1, INTENT(IN) :: cdconf
      INTEGER, INTENT(IN) :: kstrowl,kendrowl,knumb,kstglo
      REAL, INTENT(IN), DIMENSION(NPROMA,NFLEVG) ::
     &      pu ,pv ,pt ,pq ,pvor ,po3
     &     ,pu5,pv5,pt5,pq5,pvor5,po35
      REAL, INTENT(IN), DIMENSION(NPROMA)        :: psp,psp5,porog

!--- locals

      REAL, DIMENSION(NPROMA,NFLEVG)  ::
     &      ZUPP,ZVPP,ZTPP,ZQPP,ZZPP,ZO3PP
      REAL, DIMENSION(NPROMA)         ::
     &      ZTCW,ZRH2M,ZU10M,ZV10M,ZT2M,ZTO3
      REAL, DIMENSION(NPROMA,NANERADS) :: ZRADM
      INTEGER ICH(NANERADS)
      REAL,TARGET  :: zane   (NPROMA,NOANEF)
      REAL,POINTER :: zaneu  (:,:)
      REAL,POINTER :: zanev  (:,:)
      REAL,POINTER :: zanez  (:,:)
      REAL,POINTER :: zaneq  (:,:)
      REAL,POINTER :: zanet  (:,:)
      REAL,POINTER :: zanevor(:,:)
      REAL,POINTER :: zaneo3 (:,:)
      REAL,POINTER :: zanerad(:,:)
      REAL,POINTER :: zanetcw(:)
      REAL,POINTER :: zaneto3(:)
      REAL,POINTER :: zanerh2(:)
      REAL,POINTER :: zaneu10(:)
      REAL,POINTER :: zanev10(:)
      REAL,POINTER :: zanet2 (:)
      REAL,POINTER :: zanesp (:)
      REAL ZGP(NPROMA,NGP)

      INTEGER ist,iend,istc,iendc,ipct,ILEN,IAREA,ISOBT,ISAT,INRCH
     &       ,jlev,jrof,jch
      REAL zsign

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
      IF(LBGOBS) THEN
        zanerad=> zane(:,NANEBRAD+1: NANEBRAD+NANERADS)
        zanetcw=> zane(:,NANEBTCW+1)
        zanerh2=> zane(:,NANEBRH2+1)
        zaneu10=> zane(:,NANEBU10+1)
        zanev10=> zane(:,NANEBV10+1)
        zanet2 => zane(:,NANEBT2 +1)
      ENDIF
      IF(LSPO3) zaneo3 => zane(:,NANEBO3+1 : NANEBO3+NFLEVG)
      IF(LSPO3 .AND. LBGOBS)  zaneto3=> zane(:,NANEBTO3+1)
 
      IF(NANERADS.GT.NMXTCHU) CALL ABOR1('BGOBS: NANERADS.GT.NMXTCHU')

!--- decide whether to add or subtract squares

      if (cdconf.eq.'A') then
        zsign =  1.0
      else
        zsign = -1.0
      endif

!--- read analysis error buffer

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
     &             NLENANEB,NSTAANEB(ipct),kstglo,
     &             LIOANE,istc,iendc,NPCKFANE,NEXPBANE,zane)

!--- read surface fields

      CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,GPPBUF,NLENGPPB,
     &            NSTAGPPB(IPCT),KSTGLO,LIOGPP,
     &            ISTC,IENDC,NPCKFGP,NEXPBGP,ZGP)

!--- calculate observed quantites, at g.p.
!--- prepare request of a number of tovs channels and channel numbers

      ILEN=1+iend-ist
      IF(LBGOBS) THEN
        IAREA=1
        ISOBT=1
        ISAT=IAREA
        INRCH =NANERADS
        ICH(:)=NANERADL(:)
!--- MVFITM=lsm,  MTSLNU0=surface temp,
!--- MQLINU0=WS,  MFSNNU0=SN,  MVFZ0F=Z0  ,MVFVEG=VEG
        call BGOBS(cdconf,ILEN,ISAT,ICH,INRCH,porog
     &            ,ZGP(ist,MVFITM) ,ZGP(ist,MTSLNU0),ZGP(ist,MQLINU0)
     &            ,ZGP(ist,MFSNNU0),ZGP(ist,MVFZ0F) ,ZGP(ist,MVFVEG)
     &            ,PU(ist,1),PV(ist,1),PT(ist,1) 
     &            ,PQ(ist,1) ,PO3(ist,1),PSP(ist)
     &            ,PU5(ist,1),PV5(ist,1),PT5(ist,1)
     &            ,PQ5(ist,1),PO35(ist,1),PSP5(ist)
     &            ,ZUPP(ist,1),ZVPP(ist,1),ZTPP(ist,1)
     &            ,ZQPP(ist,1),ZO3PP(ist,1)
     &            ,ZRADM(ist,1),ZZPP(ist,1),ZTCW(ist),ZTO3(ist)
     &            ,ZRH2M(ist),ZU10M(ist),ZV10M(ist),ZT2M(ist))
      ELSE
!--- calculate linearized geopotential
        call SIGAM(NPROMA,1,ZZPP(ist,1),pt(ist,1),psp(ist),ILEN)
        do jlev=1,NFLEVG
          do jrof=ist,iend
            ZUPP(jrof,jlev)=pu(jrof,jlev)
            ZVPP(jrof,jlev)=pv(jrof,jlev)
            ZTPP(jrof,jlev)=pt(jrof,jlev)
            ZQPP(jrof,jlev)=pq(jrof,jlev)
            IF(LSPO3) ZO3PP(jrof,jlev)=po3(jrof,jlev)
          enddo
        enddo
      ENDIF

!--- accumulate model upper air variances

      do jlev=1,NFLEVG
!OCL NOALIAS
        do jrof=ist,iend
          zaneu  (jrof,jlev) = zaneu(jrof,jlev)
     &                        +zsign*ZUPP(jrof,jlev)**2
          zanev  (jrof,jlev) = zanev(jrof,jlev)
     &                        +zsign*ZVPP(jrof,jlev)**2
          zanet  (jrof,jlev) = zanet(jrof,jlev)
     &                        +zsign*ZTPP(jrof,jlev)**2
          zanez  (jrof,jlev) = zanez(jrof,jlev)
     &                        +zsign*ZZPP(jrof,jlev)**2
          zaneq  (jrof,jlev) = zaneq(jrof,jlev)
     &                        +zsign*ZQPP(jrof,jlev)**2
          zanevor(jrof,jlev) = zanevor(jrof,jlev)
     &                        +zsign*pvor(jrof,jlev)**2
          IF(LSPO3) zaneo3(jrof,jlev) = zaneo3(jrof,jlev)
     &                        +zsign*ZO3PP(jrof,jlev)**2
        enddo
      enddo

!--- accumulate tovs radiance variances

      IF(LBGOBS) THEN
        do jch=1,NANERADS
!OCL NOALIAS
          do jrof=ist,iend
            zanerad(jrof,jch) = zanerad(jrof,jch)
     &                         +zsign*ZRADM(jrof,jch)**2
          enddo
        enddo
      ENDIF

!--- accumulate model surface variances

!OCL NOALIAS
      do jrof=ist,iend
        zanesp(jrof)  = zanesp(jrof)  + zsign*psp(jrof)**2
        IF(LBGOBS) THEN
          zanetcw(jrof) = zanetcw(jrof) + zsign*ZTCW(jrof)**2
          zanerh2(jrof) = zanerh2(jrof) + zsign*ZRH2M(jrof)**2
          zaneu10(jrof) = zaneu10(jrof) + zsign*ZU10M(jrof)**2
          zanev10(jrof) = zanev10(jrof) + zsign*ZV10M(jrof)**2
          zanet2 (jrof) = zanet2 (jrof) + zsign*ZT2M(jrof)**2
          IF(LSPO3) zaneto3(jrof) = zaneto3(jrof) + zsign*ZTO3(jrof)**2
        ENDIF
      enddo

!--- write buffer

      call SC2WRG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &             NLENANEB,NSTAANEB(ipct),kstglo,
     &             LIOANE,istc,iendc,NPCKFANE,NEXPBANE,zane)

      return
      end
