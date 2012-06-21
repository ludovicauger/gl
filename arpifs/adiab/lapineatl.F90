SUBROUTINE LAPINEATL(KSTART,KPROF,KSTGLO,KASLB1,KPROMA,KFLDN,KFLDX &
                 &,KBUF &
                 &,PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO &
                 &,PGNORDL,PGNORDM,PINDX,PINDY &
                 &,PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL &
                 &,PURL05,PVRL05,PWRL05 &
                 &,PURL5,PVRL5,PWRL5 &
                 &,PQX,PQY,PR,PS &
                 &,PQX5,PQY5,PR5,PS5 &
                 &,KL0,KLH0,PDLO &
                 &,PDLAT,PCLA,KLEV,PDVER,PVINTW &
                 &,PDLO5 &
                 &,PDLAT5,PCLA5,PDVER5,PVINTW5 &
                 &,PCOSCO,PSINCO,PCOPHI,PSINLA &
                 &,PLEV &
                 &,PCOSCO5,PSINCO5,PCOPHI5,PSINLA5 &
                 &,PLEV5 &
                 &,KDLX)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,&
            &NDGENG   ,NDGENL   ,NDGUN    ,NDGUX    ,NDLUN    ,&
            &NDLUX    ,NFLEVG   ,NFPASS   ,NDGSAH   ,NDGENH   ,&
            &NRLEVX   ,LGPO3    ,LGPL     ,LGPI     ,&
            &LGPA     ,LSPL     ,LSPI     ,LSPA     ,LSPO3
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LVENIN   ,LNHDYN   ,LRPLANE  ,LCUD    
USE YOMDYN   , ONLY : RCUDWM   ,NVLAG    ,NWLAG    ,&
            &NTLAG    ,NQLAG    ,NSPDLAG  ,NSVDLAG  ,NITMP    ,&
            &VMAX1    ,VMAX2    ,VESL     ,VETAON   ,&
            &VETAOX   ,LVADRES  ,LADVAMV  ,LADVF    ,LCORAN   ,&
            &LQMW     ,LQMHW    ,LQMT     ,LQMHT    ,LQMP     ,&
            &LQMHP    ,LQMQ     ,LQMHQ    ,LQMV     ,LQMHV    ,&
            &LQMPD    ,LQMHPD   ,LQMVD    ,LQMHVD   ,&
            &L2TLFF   ,LHVSV    ,LSETTLS  ,LELTRA
USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA
USE YOMLEG   , ONLY : RLATI    ,RIPI0    ,RIPI1    ,RIPI2
USE YOMGEM   , ONLY : NLOENG   ,VETAH    ,VDELB    ,VETAF    ,&
            &VCUICO   ,NVAUTF   ,NVAUTN   ,&
            &NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,R4JP     ,&
            &RC2P1    ,RC2M1    ,VRLEVX
USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMRIP   , ONLY : RDTSA    ,RDTS62   ,RDTS22   ,RTDT
USE YOMSC2   , ONLY : NSLWIDE
USE YOMMP    , ONLY : NSLOFF   ,NFRSTLOFF
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : LMPHYS

#ifdef DOC
!**** *LAPINEATLJ* - semi-LAgrangian scheme:(Trajectory)
!                                         (tangent-linear version)
!                Interface subroutine for interpolations and lagrangian
!                trends. (Programme INterface d'Ensemble).

!     Purpose.
!     --------
!           Grid point calculations in dynamics.

!           Computes the medium point then the origin point.
!           Computes the weights ready for interpolations at origin point.

!**   Interface.
!     ----------
!        *CALL* *LAPINEATL(.....)

!        Explicit arguments :
!        --------------------
!        INPUT:
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KSTGLO  - global offset into nproma buffer.
!          KASLB1  - horizontal dimension for semi-Lagrangian buffer.
!          KPROMA  - horizontal dimension.
!          KFLDN   - number of the first field for semi-lag variables.
!          KFLDX   - number of the last field for semi-lag variables.
!          KBUF    - number of buffers.
!          PCOLON  - cos(computational sphere longitude).
!          PSILON  - sin(computational sphere longitude).
!          PGM     - mapping factor.
!          PGEMU   - sin(geographical latitude).
!          PGSQM2  - cos(geographical latitude).
!          PGECLO  - cos(geographical longitude).
!          PGESLO  - sin(geographical longitude).
!          PGNORDL - zonal component of the vector pointed towards the
!                    true North pole.
!          PGNORDM - meridian component of the vector pointed towards the
!                    true North pole.
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          PURL0   - U-component of the wind, to be interpolated.
!          PVRL0   - V-component of the wind, to be interpolated.
!          PWRL0   - W-component of the wind, to be interpolated.
!          PURL    - U-component of the wind for research of medium point.
!          PVRL    - V-component of the wind for research of medium point.
!          PWRL    - W-component of the wind for research of medium point.
!                    in the continuity equation.
! ----------------------- trajectory variables --------------------------
!          PURL05  - U-component of the wind, to be interpolated.
!          PVRL05  - V-component of the wind, to be interpolated.
!          PWRL05  - W-component of the wind, to be interpolated.
!          PURL5   - U-component of the wind for research of medium point.
!          PVRL5   - V-component of the wind for research of medium point.
!          PWRL5   - W-component of the wind for research of medium point.
! -----------------------------------------------------------------------
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!          PDLO    - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          PDLAT   - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          KLEV    - lower level of the vertical interpolation
!                    grid needed for vertical interpolations.
!          PDVER   - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW  - Vertical cubic interpolation weights.
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: x - coordinate (fractional system).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: y - coordinate (fractional system).
!          PSINLA  - sinus of the interpolation point geographical latitude.
!          PCOPHI  - cosinus of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV    - vertical coordinate of the interpolation point.
!          KDLX    - for the package of latitudes considered, and level JLEV:
!                     KDLX(JLEV)=0: all origin points O' verify level(O')=JLEV.
!                     KDLX(JLEV)>0: level(O') may be different from JLEV.
!       TRAJECTORY VARIABLES :
!          PDLO5   - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          PDLAT5  - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA5   - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDVER5  - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW5 - Vertical cubic interpolation weights.
!          PCOSCO5 - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: x - coordinate (fractional system).
!          PSINCO5 - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: y - coordinate (fractional system).
!          PSINLA5 - sinus of the interpolation point geographical latitude.
!          PCOPHI5 - cosinus of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV5   - vertical coordinate of the interpolation point.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.    LARMESTL - Computes the medium point coordinates
!     ----------               then interpolations at this point.
!                   LAIDEPTL - Computes the origin point coordinates
!                              then interpolations at this point.
!                   Called by CALL_SL_TL.

!     Reference.
!     ----------
!        ARPEGE documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 99/07/13
!        Modified 00-02-07 by C. Temperton: removed redundant use of PDP0
!                                           when NVLAG=3 (contained zero!)
!        Modified August 2000 by Deborah Salmond to split into _traj and _int
!        Modified 00-11-09 by C. Temperton: streamlining.
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.

!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     INPUT:
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KSTGLO
INTEGER_M,INTENT(IN) ::  KASLB1
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KFLDN
INTEGER_M,INTENT(IN) ::  KFLDX
INTEGER_M,INTENT(IN) ::  KBUF
REAL_B,INTENT(IN) ::  PCOLON (KPROMA )
REAL_B,INTENT(IN) ::  PSILON (KPROMA )
REAL_B,INTENT(IN) ::  PGM    (KPROMA )
REAL_B,INTENT(IN) ::  PGEMU  (KPROMA )
REAL_B,INTENT(IN) ::  PGSQM2 (KPROMA )
REAL_B,INTENT(IN) ::  PGECLO (KPROMA )
REAL_B,INTENT(IN) ::  PGESLO (KPROMA )
REAL_B,INTENT(IN) ::  PGNORDL(KPROMA )
REAL_B,INTENT(IN) ::  PGNORDM(KPROMA )
REAL_B,INTENT(IN) ::  PINDX  (KPROMA )
REAL_B,INTENT(IN) ::  PINDY  (KPROMA )
REAL_B,INTENT(IN) ::  PURL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PWRL0 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PURL  (KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVRL  (KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PWRL  (KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PURL05 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL05 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PWRL05 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PURL5  (KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVRL5  (KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PWRL5  (KPROMA,NFLEVG)

!     WORKSPACE:

!     trigonometric arrays.

REAL_B :: PSINCO(KPROMA,NFLEVG)
REAL_B :: PCOSCO(KPROMA,NFLEVG)
REAL_B :: PSINLA(KPROMA,NFLEVG)
REAL_B :: PCOPHI(KPROMA,NFLEVG)
REAL_B :: PLEV  (KPROMA,NFLEVG)
REAL_B :: PQX   (KPROMA,NFLEVG)
REAL_B :: PQY   (KPROMA,NFLEVG)
REAL_B :: PR    (KPROMA,NFLEVG)
REAL_B :: PS    (KPROMA,NFLEVG)
REAL_B :: PSINCO5(KPROMA,NFLEVG)
REAL_B :: PCOSCO5(KPROMA,NFLEVG)
REAL_B :: PSINLA5(KPROMA,NFLEVG)
REAL_B :: PCOPHI5(KPROMA,NFLEVG)
REAL_B :: PLEV5  (KPROMA,NFLEVG)
REAL_B :: PQX5   (KPROMA,NFLEVG)
REAL_B :: PQY5   (KPROMA,NFLEVG)
REAL_B :: PR5    (KPROMA,NFLEVG)
REAL_B :: PS5    (KPROMA,NFLEVG)

REAL_B,INTENT(OUT) :: PDLO (KPROMA,NFLEVG,0:3)
INTEGER_M,INTENT(OUT) :: KL0 (KPROMA,NFLEVG,0:3)
INTEGER_M,INTENT(OUT) :: KLH0 (KPROMA,NFLEVG,0:3)
REAL_B,INTENT(OUT) :: PDLAT(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PCLA(KPROMA,NFLEVG,2:4)
INTEGER_M,INTENT(OUT) :: KLEV(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PDVER(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PVINTW(KPROMA,NFLEVG,2:4)
REAL_B,INTENT(INOUT) :: PDLO5 (KPROMA,NFLEVG,0:3)
REAL_B,INTENT(INOUT) :: PDLAT5(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PCLA5(KPROMA,NFLEVG,2:4)
REAL_B,INTENT(INOUT) :: PDVER5(KPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PVINTW5(KPROMA,NFLEVG,2:4)

INTEGER_M :: KDLX(NFLEVG)

!     LOCAL:

!     geographical parameters.

!REAL_B :: ZGMDTX(KPROMA)   !
!REAL_B :: ZGMDTY(KPROMA)   ! related to LRPLANE (TL not supported)
!REAL_B :: ZINEZV(KPROMA)   !
REAL_B :: ZLON(KPROMA,NFLEVG)
REAL_B :: ZLAT(KPROMA,NFLEVG)
REAL_B :: ZLSDEPI(NDGSAH:NDGENH)
REAL_B :: ZLON5(KPROMA,NFLEVG)
REAL_B :: ZLAT5(KPROMA,NFLEVG)

INTEGER_M :: ISTALAT(NDGSAH:NDGENH)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGLGLO, IPTX, JGL, JLEV, JROF, JVAR

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCUTRA, LLSETTLS

!     LOCAL REAL SCALARS
REAL_B :: ZCOPHI, ZDEPI, ZDGUN, ZDGUX, ZDLUN, ZDLUX,&
          &ZDSTRET, ZDV, ZPHI, ZPIS2, &
          &ZPP, ZPP1, ZPP9, ZQQ, ZQQ1, ZQQ9, ZRR, ZSINX, &
          &ZSS, ZTXO, ZTYO, &
          &ZCOPHI5, ZPHI5, ZPP5, ZPP95, ZQQ5, ZQQ95, &
          &ZRR5, ZSINX5, ZSS5


!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS:
!              ----------------------------

ZDEPI  =_TWO_*RPI
ZPIS2  =_HALF_*RPI

ZDSTRET=_TWO_*RSTRET
DO JGL=MAX(NDGSAG,NDGSAL+NFRSTLOFF-NSLWIDE)-NFRSTLOFF,&
 &MIN(NDGENG,NDGENL+NFRSTLOFF+NSLWIDE)-NFRSTLOFF
  IGLGLO=JGL+NFRSTLOFF
  ZLSDEPI(JGL)=REAL(NLOENG(IGLGLO),JPRB)/ZDEPI
ENDDO

!     Dirty specification of LCUTRA:
LLCUTRA=.FALSE.

IF(LRPLANE) THEN            !!! T/L not supported !!!
! ZDLUN=REAL(NDLUN,JPRB)
! ZDLUX=REAL(NDLUX,JPRB)
! ZDGUN=REAL(NDGUN,JPRB)
! ZDGUX=REAL(NDGUX,JPRB)
! DO JROF = KSTART, KPROF
!   ZGMDTX (JROF)=_HALF_*PGM(JROF)*RTDT/EDELX
!   ZGMDTY (JROF)=_HALF_*PGM(JROF)*RTDT/EDELY
!   ZINEZV(JROF)=MAX(_ZERO_,SIGN(_ONE_,(PINDX(JROF)-ZDLUN)*&
!    &(ZDLUX-PINDX(JROF))))*&
!    &MAX(_ZERO_,SIGN(_ONE_,(PINDY(JROF)-ZDGUN)*(ZDGUX-PINDY(JROF))))
! ENDDO
ENDIF

DO JGL=NDGSAH,NDGENH
  ISTALAT(JGL)=NSLOFF(JGL)
ENDDO

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE MEDIUM POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

LLSETTLS=LSETTLS.AND.(.NOT.LELTRA)
IF (LRPLANE) THEN    !!! T/L NOT DONE !!!

! CALL ELARMESTL(....)

ELSE

  CALL LARMESTL(KASLB1,KPROMA,KSTART,KPROF,NFLEVG,NDGSAH &
   &,NDGENH,KFLDN,KFLDX &
   &,NDLUN,NDLUX,NDGUN,NDGUX &
   &,NULOUT,KBUF,ISTALAT &
   &,NITMP,LRPLANE,LLSETTLS,LLCUTRA,LELTRA &
   &,PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL &
   &,PURL05,PVRL05,PWRL05,PURL5,PVRL5,PWRL5 &
   &,VETAF,VETAH,NVAUTF,NVAUTN,VCUICO,NRLEVX,VRLEVX &
   &,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2 &
   &,RDTSA,RDTS62,RDTS22,RTDT &
   &,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)&
   &,RIPI1(NDGSAH),RIPI2(NDGSAH) &
   &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
   &,PGNORDL,PGNORDM &
   &,ZLON,ZLAT &
   &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV &
   &,PR,PS  &
   &,ZLON5,ZLAT5 &
   &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5 &
   &,PR5,PS5 &
   &,KL0,KLH0,PDLO &
   &,PDLAT,PCLA,KLEV,PDVER,PVINTW &
   &,PDLO5 &
   &,PDLAT5,PCLA5,PDVER5,PVINTW5)

ENDIF

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE ORIGIN POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

CALL LAIDEPTL(KASLB1,KPROMA,KSTART,KPROF,NFLEVG,NDGSAH,NDGENH,KFLDN &
           &,KFLDX,NDLUN,NDLUX,NDGUN,NDGUX &
           &,KBUF,ISTALAT,LRPLANE &
           &,PINDX,PINDY,VETAF,VETAH,VETAON,VETAOX &
           &,NVAUTF,NVAUTN,VCUICO,NRLEVX,VRLEVX &
           &,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2 &
           &,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)&
           &,RIPI1(NDGSAH),RIPI2(NDGSAH) &
           &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
           &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV &
           &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5 &
           &,ZLON,ZLAT &
           &,PQX,PQY &
           &,ZLON5,ZLAT5 &
           &,PQX5,PQY5 &
           &,KL0,KLH0,PDLO &
           &,PDLAT,PCLA,KLEV,PDVER,PVINTW &
           &,PDLO5 &
           &,PDLAT5,PCLA5,PDVER5,PVINTW5)



RETURN
END SUBROUTINE LAPINEATL
