SUBROUTINE LAPINE5(KSTART,KPROF,KSTGLO,KASLB1,KPROMA,KFLDN,KFLDX &
                 &,KBUF &
                 &,PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO &
                 &,PGNORDL,PGNORDM,PINDX,PINDY &
                 &,PURL05,PVRL05,PWRL05 &
                 &,PURL5,PVRL5,PWRL5 &
                 &,PR5,PS5 &
                 &,PUF5,PVF5,PWF5 &
                 &,KL0,KLH0,PDLO5 &
                 &,PDLAT5,PCLA5,KLEV,PDVER5,PVINTW5 &
                 &,PCOSCO5,PSINCO5,PCOPHI5,PSINLA5 &
                 &,PLEV5 &
                 &,PCOSCO6,PSINCO6,PCOPHI6,PSINLA6 &
                 &,PLEV6 &
                 &,CDLOCK)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,&
            &NDGENG   ,NDGENL   ,NDGUNG   ,NDGUXG   ,NDLUNG   ,&
            &NDLUXG   ,NFLEVG   ,NFPASS   ,NDGSAH   ,NDGENH   ,&
            &NRLEVX   ,LGPO3    ,LGPL     ,LGPI     ,&
            &LGPA     ,LSPL     ,LSPI     ,LSPA     ,LSPO3
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LNHDYN   ,LRPLANE  ,&
! === begin of obsolete SLNI3TL scheme ========================================
            &LVENIN
! ===  end  of obsolete SLNI3TL scheme ========================================
USE YOMDYN   , ONLY : NITMP    ,&
            &VMAX1    ,VMAX2    ,VESL     ,VETAON   ,&
            &VETAOX   ,LADVAMV  ,LADVF    ,&
            &L2TLFF   ,LHVSV    ,LSETTLS  ,LELTRA
USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA
USE YOMLEG   , ONLY : RLATI    ,RIPI0    ,RIPI1    ,RIPI2
USE YOMGEM   , ONLY : NLOENG   ,VETAH    ,VDELB    ,VETAF    ,&
            &VCUICO   ,NVAUTF   ,NVAUTN   ,&
            &NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,R4JP     ,&
            &RC2P1    ,RC2M1    ,VRLEVX
USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMRIP   , ONLY : RDTSA    ,RDTS62   ,RDTS22   ,RTDT
USE YOMSC2   , ONLY : NSLWIDE  ,NFLDSLB1 ,NSLB1
USE YOMMP    , ONLY : NSLOFF   ,NFRSTLOFF
USE YOEPHY   , ONLY : LEPHYS
USE YOMPHY   , ONLY : LMPHYS
USE YOMSEP   , ONLY : NVSEPC   ,NVSEPL

#ifdef DOC
!**** *LAPINE5* - semi-LAgrangian scheme:(Trajectory)
!                                           (adjoint version)
!                Interface subroutine for interpolations and lagrangian
!                trends. (Programme INterface d'Ensemble).

!     Purpose.
!     --------
!           Grid point calculations in dynamics.

!           Computes the medium point then interpolations at this point.
!           Computes the origin point then interpolations at this point.
!           Computes lagrangian trends.

!           Remark: AD code matches with an old version of the direct + TL
!           code where "LAPINE" had not yen been splitted into LAPINEA+LAPINEB.
!           Rewriting (using LAPINEAAD+LAPINEBAD) and cleaning (especially
!           comments and declaration of dummy arguments) has to be done
!           in the future.

!**   Interface.
!     ----------
!        *CALL* *LAPINE5(.....)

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
! ----------------------- trajectory variables --------------------------
!          PURL05  - U-component of the wind, to be interpolated.
!          PVRL05  - V-component of the wind, to be interpolated.
!          PWRL05  - "etadot", to be interpolated.
!          PURL5   - U-component of the wind for research of medium point.
!          PVRL5   - V-component of the wind for research of medium point.
!          PWRL5   - "etadot" for research of medium point.
! -----------------------------------------------------------------------

!        INPUT AND OUTPUT:
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!          KLEV    - lower level of the vertical interpolation
!                    grid needed for vertical interpolations.
! ----------------------- trajectory variables --------------------------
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
!          PSINLA5 - sine of the interpolation point geographical latitude.
!          PCOPHI5 - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV5   - vertical coordinate of the interpolation point.
! -----------------------------------------------------------------------

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.    SLADJTR  - Computes the medium point coordinates then
!     ----------               interpolations at this point. (repeat of
!                              LARMES, intermediate results saved)
!                   LAIDEP   - Computes the origin point coordinates     
!                             then interpolations at this point.
!                   Called by CALL_SL_AD.

!     Reference.
!     ----------
!        ARPEGE documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 99/10/15
!        Modified 00-02-07 by C. Temperton: removed redundant use of PDP0
!                                           when NVLAG=3 (contained zero!)
!        Modified 00-02-09 by C. Temperton: added PCL0 and PCL05 in call to
!                        LAINORAD (for improved vectorization in LARCINAD)
!                                           - also added NVSEP.
!        Modified 00-06-15 by C. Temperton: NVSEP -> NVSEPC,NVSEPL. 
!        Modified August 2000 by Deborah Salmond to split into _traj and _int
!        Modified 00-11-10 by C. Temperton: streamlining.
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!        Modified 01-06-26 by K. YESSAD: update dummy arguments of LAIDEP.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        R. El Khatib : 01-08-07 Pruning options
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
INTEGER_M ::  KBUFP(NDGSAG:NDGENG)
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
REAL_B,INTENT(IN) ::  PURL05 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PVRL05 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PWRL05 (KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN) ::  PURL5  (KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PVRL5  (KPROMA,NFLEVG)
REAL_B,INTENT(IN) ::  PWRL5  (KPROMA,NFLEVG)

REAL_B,INTENT(OUT) :: PDLO5 (KPROMA,NFLEVG,0:3)
INTEGER_M,INTENT(OUT) :: KL0 (KPROMA,NFLEVG,0:3)
INTEGER_M,INTENT(OUT) :: KLH0 (KPROMA,NFLEVG,0:3)
REAL_B,INTENT(OUT) :: PDLAT5(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PCLA5(KPROMA,NFLEVG,2:4)
INTEGER_M,INTENT(OUT) :: KLEV(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PDVER5(KPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PVINTW5(KPROMA,NFLEVG,2:4)

!     WORKSPACE:

!     trigonometric arrays.

REAL_B :: PSINCO5(KPROMA,NFLEVG,NITMP)
REAL_B :: PCOSCO5(KPROMA,NFLEVG,NITMP)
REAL_B :: PSINLA5(KPROMA,NFLEVG,NITMP)
REAL_B :: PCOPHI5(KPROMA,NFLEVG,NITMP)
REAL_B :: PLEV5  (KPROMA,NFLEVG,NITMP)
REAL_B :: ZP5    (KPROMA,NFLEVG)
REAL_B :: ZQ5    (KPROMA,NFLEVG)
REAL_B :: PR5    (KPROMA,NFLEVG,NITMP-1)
REAL_B :: PS5    (KPROMA,NFLEVG,NITMP-1)
REAL_B :: PSINCO6(KPROMA,NFLEVG)
REAL_B :: PCOSCO6(KPROMA,NFLEVG)
REAL_B :: PSINLA6(KPROMA,NFLEVG)
REAL_B :: PCOPHI6(KPROMA,NFLEVG)
REAL_B :: PLEV6  (KPROMA,NFLEVG)

!     interpolated quantities arrays.

REAL_B :: PUF5(KPROMA,NFLEVG,NITMP-1)
REAL_B :: PVF5(KPROMA,NFLEVG,NITMP-1)
REAL_B :: PWF5(KPROMA,NFLEVG,NITMP-1)

! * INPUT-TEST:
CHARACTER*7,INTENT(IN) :: CDLOCK

!     geographical parameters.

!REAL_B :: ZGMDTX(KPROMA) ! related to LDPLANE - not supported.
!REAL_B :: ZGMDTY(KPROMA)
!REAL_B :: ZINEZV(KPROMA)
REAL_B :: ZLSDEPI(NDGSAH:NDGENH)
REAL_B :: ZLON5(KPROMA,NFLEVG)
REAL_B :: ZLAT5(KPROMA,NFLEVG)

INTEGER_M :: ISTALAT(NDGSAH:NDGENH)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGLGLO, IHVIO, IVSEPC, IVSEPL, JGL
INTEGER_M :: JROF ! lrplane=.T. only: AD not yet coded.

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLSETTLS, LLADJO, LLVSEP

!     LOCAL REAL SCALARS
REAL_B :: ZDEPI, ZDSTRET, ZPIS2, ZUSELESS1, ZUSELESS2
REAL_B :: ZDGUN, ZDGUX, ZDLUN, ZDLUX ! lrplane=.T. only: AD not yet coded.

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAPINE5') CALL ABOR1('LAPINE5: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS:

ZDEPI  =_TWO_*RPI
ZPIS2  =_HALF_*RPI

ZDSTRET=_TWO_*RSTRET
DO JGL=MAX(NDGSAG,NDGSAL+NFRSTLOFF-NSLWIDE)-NFRSTLOFF,&
 &MIN(NDGENG,NDGENL+NFRSTLOFF+NSLWIDE)-NFRSTLOFF
  IGLGLO=JGL+NFRSTLOFF
  ZLSDEPI(JGL)=REAL(NLOENG(IGLGLO),JPRB)/ZDEPI
ENDDO

LLADJO=.TRUE.  ! tells LAIDEP it's being called from LAPINE5

!IF(LRPLANE) THEN          ! (T/L not done) !
!  ZDLUN=REAL(NDLUNG,JPRB)
!  ZDLUX=REAL(NDLUXG,JPRB)
!  ZDGUN=REAL(NDGUNG,JPRB)
!  ZDGUX=REAL(NDGUXG,JPRB)
!  DO JROF = KSTART, KPROF
!    ZGMDTX (JROF)=_HALF_*PGM(JROF)*RTDT/EDELX
!    ZGMDTY (JROF)=_HALF_*PGM(JROF)*RTDT/EDELY
!    ZINEZV(JROF)=MAX(_ZERO_,SIGN(_ONE_,(PINDX(JROF)-ZDLUN)*&
!     &(ZDLUX-PINDX(JROF))))*&
!     &MAX(_ZERO_,SIGN(_ONE_,(PINDY(JROF)-ZDGUN)*(ZDGUX-PINDY(JROF))))
!  ENDDO
!ENDIF

DO JGL=NDGSAH,NDGENH
  ISTALAT(JGL)=NSLOFF(JGL)
ENDDO
!     ------------------------------------------------------------------

!              FIRST RERUN TRAJECTORY CALCULATIONS
!              -----------------------------------

LLSETTLS=LSETTLS.AND.(.NOT.LELTRA)
CALL SLADJTR(KASLB1,KPROMA,KSTART,KPROF,NFLEVG,NDGSAH,NDGENH &
           &,KFLDN,KFLDX,NDLUNG,NDLUXG,NDGUNG,NDGUXG &
           &,NULOUT,KBUF,ISTALAT,KBUFP,NITMP &
           &,LRPLANE,LLSETTLS,LELTRA &
           &,PURL05,PVRL05,PWRL05,PURL5,PVRL5,PWRL5 &
           &,VETAF,VETAH,NVAUTF,NVAUTN,VCUICO,NRLEVX,VRLEVX &
           &,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2 &
           &,RDTSA,RDTS62,RDTS22,RTDT &
           &,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)&
           &,RIPI1(NDGSAH),RIPI2(NDGSAH)&
           &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
           &,PGNORDL,PGNORDM &
           &,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5 &
           &,PR5,PS5,PUF5,PVF5,PWF5 &
           &,'SLADJTR')

PCOSCO6(KSTART:KPROF,:)=PCOSCO5(KSTART:KPROF,:,NITMP)
PSINCO6(KSTART:KPROF,:)=PSINCO5(KSTART:KPROF,:,NITMP)
PSINLA6(KSTART:KPROF,:)=PSINLA5(KSTART:KPROF,:,NITMP)
PCOPHI6(KSTART:KPROF,:)=PCOPHI5(KSTART:KPROF,:,NITMP)
PLEV6  (KSTART:KPROF,:)=PLEV5  (KSTART:KPROF,:,NITMP)

!     ------------------------------------------------------------------

IHVIO=0
LLVSEP=.FALSE.

CALL LAIDEP(KASLB1,KPROMA,KSTART,KPROF,NFLEVG &
 &,NDGSAH,NDGENH,KFLDN,KFLDX,NDLUNG,NDLUXG,NDGUNG,NDGUXG &
 &,IHVIO,LLVSEP,KBUF,ISTALAT &
! === begin of obsolete SLNI3TL scheme ========================================
 &,LVENIN &
! ===  end  of obsolete SLNI3TL scheme ========================================
 &,LLADJO,LRPLANE &
 &,PINDX,PINDY &
 &,VETAF,VETAH,VETAON,VETAOX &
 &,NRLEVX,NVAUTF,NVAUTN,VCUICO,VRLEVX &
 &,NSTTYP,ZDSTRET,RC2M1,RC2P1,R4JP,RPI,ZDEPI,ZPIS2 &
 &,RLOCEN,RMUCEN,ZLSDEPI,RLATI(NDGSAH),RIPI0(NDGSAH)&
 &,RIPI1(NDGSAH),RIPI2(NDGSAH) &
 &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
 &,IVSEPC,IVSEPL &
 &,PCOSCO6,PSINCO6,PSINLA6,PCOPHI6,PLEV6 &
 &,ZLON5,ZLAT5 &
 &,ZP5,ZQ5 &
 &,KL0,KLH0,PDLO5 &
 &,PDLAT5,PCLA5,KLEV,PDVER5,PVINTW5 &
 &,ZUSELESS1,ZUSELESS2 &
 &,'LAIDEP')


RETURN
END SUBROUTINE LAPINE5
