SUBROUTINE LAPINEA(KSTART,KPROF,KSTGLO,KASLB1 &
 &,KPROMA,KFLDN,KFLDX,KBUF,KVSEPC,KVSEPL &
 &,PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO &
 &,PGNORDL,PGNORDM,PINDX,PINDY &
 &,PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL &
 &,PQX,PQY,PR,PS &
 &,PUF,PVF &
 &,KL0,KLH0,PDLO &
 &,PDLAT,PCLA,KLEV,PDVER,PVINTW &
 &,PCOSCO,PSINCO,PCOPHI,PSINLA &
 &,PLEV,KDLX)



#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,&
            &NDGENG   ,NDGENL   ,NDGUN    ,NDGUX    ,NDLUN    ,&
            &NDLUX    ,NFLEVG   ,NFPASS   ,NDGSAH   ,NDGENH   ,&
            &NRLEVX   ,LGPO3    ,LGPL     ,LGPI     ,&
            &LGPA     ,LSPQ     ,LSPO3    ,LSPL     ,LSPI     ,LSPA
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LVENIN   ,LNHDYN   ,LRPLANE
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : NVLAG     ,NWLAG    ,&
            &NTLAG    ,NQLAG    ,NSPDLAG  ,NSVDLAG  ,NITMP    ,&
            &VMAX1    ,VMAX2    ,VESL     ,VETAON   ,&
            &VETAOX   ,LVADRES  ,LADVAMV  ,LADVF    ,LCORAN   ,&
            &L2TLFF   ,LHVSV    ,LHVO3    ,LSETTLS  ,LELTRA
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
USE YOMSEP   , ONLY : LFINDVSEP

#ifdef DOC
!**** *LAPINEA* - semi-LAgrangian scheme(Trajectory):
!                Interface subroutine for interpolations and lagrangian
!                trends. (Programme INterface d'Ensemble).

!     Purpose.
!     --------
!           Grid point calculations in dynamics.

!           Computes the medium point then the origin point.
!           Computes the weights ready for interpolations at origin point.

!**   Interface.
!     ----------
!        *CALL* *LAPINEA(.....)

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

!        INPUT AND OUTPUT:
!          KVSEPC  - vertical separation (used in S/L adjoint of cubic interp.)
!          KVSEPL  - vertical separation (used in S/L adjoint, linear interp.)
!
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


!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.    LARMES       - Computes the medium point coordinates
!     ----------                   then interpolations at this point.
!                   ELARMES      - idem for plane geometry.
!                   LAIDEP       - Computes the origin point coordinates then
!                                  interpolations at this point.
!                   Called by CALL_SL.

!     Reference.
!     ----------
!        ARPEGE documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        K. YESSAD after the subroutine CPLGDY2 written by
!        Maurice IMBARD   METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : JUNE 1991.
!        Modifications:
!        K. YESSAD (METEO-FRANCE CNRM/GMAP).  22/11/1991.
!        K. YESSAD: FEBRUARY 1992.
!        K. YESSAD: MAY 1992.
!        M. HORTAL (ECMWF) and K. YESSAD (CNRM/GMAP): 04/11/1992.
!        K. YESSAD: DECEMBER 1992 (non interpolating vertical scheme and
!                   some cleaning, introduction of a decentering factor
!                   in semi-implicit terms and terms averaged along the
!                   semi-lagrangian trajectory).
!        K. YESSAD: MARCH 1993 (non interpolating vertical scheme
!                   with exact residual advections, LVADRES=.T.).
!        Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!        M.HAMRUD: 94-01-31 Memory savings (use of "work-space")
!        Modified 94-03-23 by M. Hortal: interpolations at medium point for
!                                      semi-lagrangian momentum equations.
!        Modified 94-10-17 M. Tolstykh: CUD interpolation, variable decentering
!        K. YESSAD (JAN 1995):
!             - Introduction of array RCUDWM for optimisations of CUD-5
!               meridian derivatives.
!             - Constant part of decentering factor becomes VESLA for
!               explicit terms and vertical residual advections.
!        R. BUBNOVA (22 JAN 1995):
!             - Plane geometry, after developments of Martin Janousek.
!        K. YESSAD (AUGUST 1995):
!             - Accurate two-time level SL scheme (after Tolstykh/Janousek).
!             - Second-order decentering in two-time level SL scheme.
!             - DO loops updated according to F90 norms.
!        K. YESSAD (MARCH 1996):
!             - New option LCORAN=.T. (analytical computation of 2*Omega*Vec*r).
!        Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!        Modified 96-04-17 by C. Temperton:
!             - Refined treatment of Coriolis term in 2TL scheme
!        Modified by K. YESSAD (AUGUST 1996):
!             - Hermite cubic vertical interpolations for passive scalars.
!               Not yet coded for plane geometry.
!               Not yet coded for CUD-5 scheme.
!             - Removal of variable uncentering.
!        Modified 96-10-23 by C. Temperton / M. Hortal:
!             - Analytic treatment of Coriolis term in 2TL scheme for
!               option L2TLFF=T.
!        Modified 97-05-19 by C. Temperton: LCUTRA option added      
!               (only used for 2D model)
!        Modified by K. YESSAD (MAY 1998): adaptation of L2TLFF to LAGPHY=.F..
!        Modified July 1998 by K. YESSAD: cleaning
!             - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!             - VESLA is replaced by VESL.
!             - removal of useless dummy arguments.
!             - complete declaration of dummy arguments.
!             - correction of false comments.
!             - replace NDGSA,NDGEN by NDGSAG,NDGENG
!             - adaptation of L2TLFF to NSTTYP=2 (correction of residual bugs).
!             - LRPLANE version of L2TLFF.
!        Modified 98-05-27 by E. Holm: Order of ozone changed in call
!               and in calls to LARMES and LAINOR.
!        Modified 98-09-01 by N. Wedi, added parameters for SL-physics
!        Modified 98-12-02 by K. YESSAD: new option LRADVTORO.
!        Modified 98-12-18 by K. YESSAD and I. GOSPODINOV: option LELTRA.
!        Modified 99-11-16 by C. Temperton: added LLADJO in call to LAINOR;
!                                           allowed LSLAG+LSPO3.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 00-02-07 by C. Temperton: removed redundant use of PDP0
!                                           when NVLAG=3 (contained zero!)
!        Modified 00-02-11 by C. Temperton: added KVSEP, LFINDVSEP
!        Modified 00-06-15 by C. Temperton: NVSEP -> NVSEPC,NVSEPL.
!        Modified NOV 1999 by K. YESSAD:
!         - in 'lacudw', compute PDLAT and ILA as in 'lascaw' =>
!           'nrlatx', 'nindlat' and 'rdllat' become useless.
!        K. YESSAD (Nov 1999): cleaning
!         - recode SL3TL like SL2TL and eliminate useless interpolations
!           in continuity equation.
!           Remark: (PX0,PDP0) is now useless but has to be kept to make
!           easier a test of a pure 2D formulation of continuity equation.
!        Modified April 2000 by Malgorzata Szczech:
!         - bug corrections for thermodynamical ozon.
!         - add option "lhvo3" for thermodynamical ozon.
!        Modified August 2000 by Deborah Salmond to split into _traj and _int
!        Modified 00-11-07 by C. Temperton: streamlining.
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


! INPUT:
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KSTGLO
INTEGER_M,INTENT(IN) ::  KASLB1
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KFLDN
INTEGER_M,INTENT(IN) ::  KFLDX
INTEGER_M,INTENT(IN) ::  KBUF
INTEGER_M,INTENT(INOUT) ::  KVSEPC
INTEGER_M,INTENT(INOUT) ::  KVSEPL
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

! WORKSPACE:

! * trigonometric arrays.
REAL_B :: PSINCO(KPROMA,NFLEVG)
REAL_B :: PCOSCO(KPROMA,NFLEVG)
REAL_B :: PSINLA(KPROMA,NFLEVG)
REAL_B :: PCOPHI(KPROMA,NFLEVG)
REAL_B :: PLEV  (KPROMA,NFLEVG)
REAL_B :: PQX   (KPROMA,NFLEVG)
REAL_B :: PQY   (KPROMA,NFLEVG)
REAL_B :: PR    (KPROMA,NFLEVG)
REAL_B :: PS    (KPROMA,NFLEVG)


REAL_B :: PUF    (KPROMA,NFLEVG)
REAL_B :: PVF    (KPROMA,NFLEVG)

REAL_B,INTENT(OUT) :: PDLO (KPROMA,NFLEVG,0:3)
INTEGER_M,INTENT(OUT) :: KL0 (KPROMA,NFLEVG,0:3)
INTEGER_M,INTENT(OUT) :: KLH0 (KPROMA,NFLEVG,0:3)
REAL_B,INTENT(OUT) :: PDLAT(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PCLA(KPROMA,NFLEVG,2:4)
INTEGER_M,INTENT(OUT) :: KLEV(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PDVER(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PVINTW(KPROMA,NFLEVG,2:4)
INTEGER_M :: KDLX(NFLEVG)


! LOCAL INTEGER:
INTEGER_M :: IDLX(NFLEVG)
INTEGER_M :: IGLGLO
INTEGER_M :: IHVIO
INTEGER_M :: IPTX
INTEGER_M :: ISTALAT(NDGSAH:NDGENH)
INTEGER_M :: JGL
INTEGER_M :: JLEV
INTEGER_M :: JROF
INTEGER_M :: JVAR

! LOCAL LOGICAL:
LOGICAL :: LLADJO
LOGICAL :: LLCUTRA
LOGICAL :: LLHVSV
LOGICAL :: LLHVO3
LOGICAL :: LLSETTLS

! LOCAL REAL:
! * interpolated quantities arrays.
REAL_B :: ZWF(KPROMA,NFLEVG)
! * other quantities (declared in alphabetical order).
REAL_B :: ZCOEF
REAL_B :: ZCOPHI
REAL_B :: ZDEPI
REAL_B :: ZDGUN
REAL_B :: ZDGUX
REAL_B :: ZDLUN
REAL_B :: ZDLUX
REAL_B :: ZDSTRET
REAL_B :: ZDV
REAL_B :: ZGMDTX(KPROMA)
REAL_B :: ZGMDTY(KPROMA)
REAL_B :: ZINEZV(KPROMA)
REAL_B :: ZLAT(KPROMA,NFLEVG)
REAL_B :: ZLON(KPROMA,NFLEVG)
REAL_B :: ZLSDEPI(NDGSAH:NDGENH)
REAL_B :: ZPHI
REAL_B :: ZPIS2
REAL_B :: ZPP
REAL_B :: ZPP1
REAL_B :: ZPP9
REAL_B :: ZQQ
REAL_B :: ZQQ1
REAL_B :: ZQQ9
REAL_B :: ZRR
REAL_B :: ZSINX
REAL_B :: ZSS
REAL_B :: ZSV0
REAL_B :: ZSVL0
REAL_B :: ZTXO
REAL_B :: ZTYO

!     ------------------------------------------------------------------

!*       1.    PRELIMINAR INITIALISATIONS:
!              ---------------------------

ZDEPI=_TWO_*RPI
ZPIS2=_HALF_*RPI

ZDSTRET=_TWO_*RSTRET
DO JGL=MAX(NDGSAG,NDGSAL+NFRSTLOFF-NSLWIDE)-NFRSTLOFF,&
 &MIN(NDGENG,NDGENL+NFRSTLOFF+NSLWIDE)-NFRSTLOFF
  IGLGLO=JGL+NFRSTLOFF
  ZLSDEPI(JGL)=REAL(NLOENG(IGLGLO),JPRB)/ZDEPI
ENDDO

DO JLEV=1,NFLEVG
  IDLX(JLEV)=0
ENDDO

LLHVO3=(LSPO3.OR.LGPO3).AND.LHVO3
LLHVSV=(NFPASS > 0).AND.LHVSV
IF ((LLHVO3.OR.LLHVSV).AND.(.NOT.LVENIN)) THEN
  IHVIO=1
ELSE
  IHVIO=0
ENDIF

! * Dirty specification of LCUTRA:
LLCUTRA=.FALSE.

LLADJO=.FALSE.      ! tells LAINOR it's being called from LAPINE 

IF(LRPLANE) THEN
  ZDLUN=REAL(NDLUN,JPRB)
  ZDLUX=REAL(NDLUX,JPRB)
  ZDGUN=REAL(NDGUN,JPRB)
  ZDGUX=REAL(NDGUX,JPRB)
  DO JROF = KSTART, KPROF
    ZGMDTX (JROF)=_HALF_*PGM(JROF)*RTDT/EDELX
    ZGMDTY (JROF)=_HALF_*PGM(JROF)*RTDT/EDELY
    ZINEZV(JROF)=MAX(_ZERO_,SIGN(_ONE_,(PINDX(JROF)-ZDLUN)*&
     &(ZDLUX-PINDX(JROF))))*&
     &MAX(_ZERO_,SIGN(_ONE_,(PINDY(JROF)-ZDGUN)*(ZDGUX-PINDY(JROF))))
  ENDDO
ENDIF

DO JGL=NDGSAH,NDGENH
  ISTALAT(JGL)=NSLOFF(JGL)
ENDDO

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE MEDIUM POINT AND
!              INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

! Warning: ZSVL0,PO3Z9,PLZ9,PIZ9,PAZ9,PDUR,
!          ZSV0,ZO3Z9,ZLZ9,ZIZ9,ZAZ9
!          are not used in this call of LARMES or ELARMES.

LLSETTLS=LSETTLS.AND.(.NOT.LELTRA)
IF (LRPLANE) THEN

  CALL ABOR1('LAPINEA: NEED TO REMAKE ELARMES')

! CALL ELARMES(KASLB1,KPROMA,KSTART,KPROF,NFLEVG,NDGSAH &
!  &,NDGENH,KFLDN,KFLDX,NDLUN,NDLUX,NDGUN,NDGUX &
!  &,ICUDM,IHVIM,LHVSV,LHVO3 &
!  &,NFPASS,NULOUT,KBUF,ISTALAT &
!  &,NVLAG,NWLAG,NTLAG,NQLAG,NSVDLAG,NSPDLAG &
!  &,NITMP,VMAX1,VMAX2,LVENIN,LRPLANE,LRDAORG,LLSETTLS,LLCUTRA,LELTRA &
!  &,LNHDYN,LQMW,LQMHW,LQMT,LQMHT,LQMP,LQMHP &
!  &,LQMQ,LQMHQ,LQMV,LQMHV,LQMVD,LQMHVD,LQMPD,LQMHPD &
!  &,LLADVO3,LLADVL,LLADVI,LLADVA &
!  &,PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL &
!  &,PUL0,PVL0,PTL0,PQL0,ZSVL0,PCL0,PX0,PSVDL0,PSPDL0 &
!  &,PUZ9,PVZ9,PTZ9,PQZ9,PO3Z9,PLZ9,PIZ9,PAZ9 &
!  &,PDUR &
!  &,PINDX,PINDY,ZGMDTX,ZGMDTY &
!  &,VETAF,VETAH,NVAUTF,NVAUTN,VCUICO,NRLEVX,VRLEVX &
!  &,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2 &
!  &,RDTSA,RDTS62,RDTS22,RTDT &
!  &,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)&
!  &,RIPI1(NDGSAH),RIPI2(NDGSAH),RCUDWM &
!  &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
!  &,PGNORDL,PGNORDM &
!  &,ZLON,ZLAT &
!  &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,IDLX &
!  &,PR,PS,PDP0,PU0,PV0,PT0,PQ0,ZSV0 &
!  &,PC0,ZSVD0,ZSPD0,ZUF,ZVF,ZWF,ZUZ9,ZVZ9,ZTZ9,ZQZ9,ZO3Z9,ZLZ9 &
!  &,ZIZ9,ZAZ9)

ELSE

  CALL LARMES(KASLB1,KPROMA,KSTART,KPROF,NFLEVG,NDGSAH &
   &,NDGENH,KFLDN,KFLDX &
   &,NDLUN,NDLUX,NDGUN,NDGUX &
   &,KVSEPC,KVSEPL,LFINDVSEP &
   &,NULOUT,KBUF,ISTALAT &
   &,NITMP,VMAX1,VMAX2,LVENIN,LRPLANE,LLSETTLS,LLCUTRA,LELTRA &
   &,PURL0,PVRL0,PWRL0,PURL,PVRL,PWRL &
   &,VETAF,VETAH,NVAUTF,NVAUTN,VCUICO,NRLEVX,VRLEVX &
   &,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2 &
   &,RDTSA,RDTS62,RDTS22,RTDT &
   &,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)&
   &,RIPI1(NDGSAH),RIPI2(NDGSAH) &
   &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
   &,PGNORDL,PGNORDM &
   &,ZLON,ZLAT &
   &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,IDLX &
   &,PR,PS  &
   &,PUF,PVF,ZWF &
   &,KL0,KLH0,PDLO &
   &,PDLAT,PCLA,KLEV,PDVER,PVINTW )

ENDIF

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE ORIGIN POINT AND
!              PREPARE INTERPOLATIONS AT THIS POINT.
!              ------------------------------------

CALL LAIDEP(KASLB1,KPROMA,KSTART,KPROF,NFLEVG &
 &,NDGSAH,NDGENH,KFLDN,KFLDX,NDLUN,NDLUX,NDGUN,NDGUX &
 &,IHVIO,KVSEPC,KVSEPL,LFINDVSEP,LLADJO &
 &,KBUF,ISTALAT &
 &,LVENIN,LRPLANE &
 &,PINDX,PINDY &
 &,VETAF,VETAH,VETAON,VETAOX &
 &,NVAUTF,NVAUTN,VCUICO,NRLEVX,VRLEVX &
 &,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2 &
 &,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)&
 &,RIPI1(NDGSAH),RIPI2(NDGSAH) &
 &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
 &,IDLX &
 &,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV &
 &,ZLON,ZLAT &
 &,PQX,PQY &
 &,KL0,KLH0,PDLO &
 &,PDLAT,PCLA,KLEV,PDVER,PVINTW )

RETURN
END SUBROUTINE LAPINEA
