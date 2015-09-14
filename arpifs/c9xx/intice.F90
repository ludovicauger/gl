SUBROUTINE INTICE(YDGEOMETRY)

!**** *INTICE*  - Computes a sea-ice concentration field over the model grid

!**   Purpose.
!     -------
!       Interpolates the sea-ice concentration field from satellite data to
!       the ARPEGE grid.

!**   Interface.
!     ---------
!        *CALL* *INTICE

!**   Method.
!     ------
!       For each sea grid point, the nearest satellite data are averaged to
!       obtain the final point value. The data used are selected in a band of
!       latitude, and the weight function used is such that the data far over
!       an appropriate radius (according to the local stretching factor) are
!       0-significant.

!**   Externals.
!     ---------

!**   Author.
!     ------
!        Francoise TAILLEFER  *METEO-FRANCE*

!**   Modifications.
!     -------------
!        ORIGINAL :  2002-10-10
!          R. El Khatib : 23-Apr-2010 use disgrid_mod & diwrgrid_mod
!          G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!          T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!          O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!-----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMMP0   , ONLY : MYPROC
USE YOMGSGEOM, ONLY : YRGSGEOM_NB
USE YOMICE   , ONLY : RFICE, ROBMASK, RIALPHA, RIPORT, NREAOBS,&
 & RSATLAT, RSATLON, RSATICE  
USE YOMCST   , ONLY : RPI, RA
USE DISGRID_MOD, ONLY : DISGRID_SEND, DISGRID_RECV
USE DIWRGRID_MOD, ONLY : DIWRGRID_SEND, DIWRGRID_RECV

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
REAL(KIND=JPRB) :: ZMASK(YDGEOMETRY%YRGEM%NGPTOT), ZICE(YDGEOMETRY%YRGEM%NGPTOT), ZOBMASQ(YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZEPS, Z2PI, ZGM, ZRD2, ZFIV, ZTW, ZCLAT2, ZMAX
REAL(KIND=JPRB) :: ZLATSUP, ZLATINF, ZDLAT, ZDLONI, ZDLON, ZH2, ZMH2, ZW
INTEGER(KIND=JPIM) :: JSD, JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!**---------------------------------------------------------------------
!**      1.    MASQUE TERRE/MER.
!**            ----------------

IF (LHOOK) CALL DR_HOOK('INTICE',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NGPTOT=>YDGEM%NGPTOT, NGPTOTG=>YDGEM%NGPTOTG)
IF (MYPROC == 1) THEN
  CALL DISGRID_SEND(YDGEOMETRY,1,RFICE,1,ZMASK)
ELSE
  CALL DISGRID_RECV(YDGEOMETRY%YRGEM,1,1,ZMASK,1)
ENDIF

!**---------------------------------------------------------------------
!**      2.    DATA INTERPOLATION.
!**            ------------------

ZICE(:)=0.0_JPRB
ZOBMASQ(:)=0.0_JPRB
ZEPS=1.E-13_JPRB
ZMAX=100._JPRB
Z2PI=2.0_JPRB*RPI

! Loop over all the grid points
DO JROF = 1,NGPTOT

!  No interpolation over land
  IF (ZMASK(JROF) > 0.5_JPRB) CYCLE

!  Local "influence radius"
  ZGM=EXP(RIALPHA*(1./YRGSGEOM_NB%GM(JROF)-YRGSGEOM_NB%GM(JROF)))
  ZRD2=(RA*RA)/(RIPORT*RIPORT*ZGM*ZGM)

  ZCLAT2=1.-YRGSGEOM_NB%GEMU(JROF)*YRGSGEOM_NB%GEMU(JROF)
  ZFIV=0.0_JPRB
  ZTW=0.0_JPRB

!  Latitude band for data research (lat +/- 1.2*dist.)
  ZLATSUP=YRGSGEOM_NB%GELAT(JROF)+1.2*RIPORT*ZGM/RA
  ZLATINF=YRGSGEOM_NB%GELAT(JROF)-1.2*RIPORT*ZGM/RA

!  Loop over all the satellite data
  DO JSD = 1 , NREAOBS

    IF (RSATLAT(JSD) >= ZLATSUP) CYCLE
    IF (RSATLAT(JSD) <= ZLATINF) CYCLE

!  Observation weight calculation
    ZDLAT=YRGSGEOM_NB%GELAT(JROF)-RSATLAT(JSD)
    ZDLONI=ABS(YRGSGEOM_NB%GELAM(JROF)-RSATLON(JSD))
    ZDLON=MIN(ZDLONI,Z2PI-ZDLONI)
    ZH2=(ZDLAT*ZDLAT+ZCLAT2*ZDLON*ZDLON)*ZRD2
    ZMH2=MIN(1.0_JPRB,ZH2)
    ZW=(1.0_JPRB-ZMH2*ZMH2)*EXP(-ZH2)

!  Sum computation
    ZFIV=ZFIV+ZW*RSATICE(JSD)
    ZTW=ZTW+ZW
  ENDDO

  IF (ZTW < ZEPS) THEN
    ZICE(JROF)=-999._JPRB
    ZOBMASQ(JROF)=0.0_JPRB
  ELSE
    ZICE(JROF)=MAX(0.0_JPRB,MIN(ZMAX,ZFIV/ZTW))
    ZOBMASQ(JROF)=1.0_JPRB
  ENDIF

ENDDO

IF (ALLOCATED(RSATLON)) DEALLOCATE(RSATLON)
IF (ALLOCATED(RSATLAT)) DEALLOCATE(RSATLAT)
IF (ALLOCATED(RSATICE)) DEALLOCATE(RSATICE)

ALLOCATE(ROBMASK(NGPTOTG))

IF (MYPROC /= 1) THEN
  CALL DIWRGRID_SEND(YDGEOMETRY%YRGEM,1,1,ZICE,1)
  CALL DIWRGRID_SEND(YDGEOMETRY%YRGEM,1,1,ZOBMASQ,2)
ELSE
  CALL DIWRGRID_RECV(YDGEOMETRY,1,ZICE,1,RFICE)
  CALL DIWRGRID_RECV(YDGEOMETRY,1,ZOBMASQ,2,ROBMASK)
ENDIF

!**---------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('INTICE',1,ZHOOK_HANDLE)
END SUBROUTINE INTICE
