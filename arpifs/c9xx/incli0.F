      SUBROUTINE INCLI0


      USE PARCLI   , ONLY : JPNAV
      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NDGUN    ,NDGUX    ,
     &            NDLUN    ,NDLUX
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMCT0   , ONLY : LELAM
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMPHY   , ONLY : LSOLV
      USE YOMMCC   , ONLY : N923     ,LMCC11   ,LMCC12   ,LMCC13   ,
     &            LMCC13M  ,LMCC14   ,LMCC15   ,LMCC16   ,LMCC17   ,
     &            LMCC18   ,LMCC19   ,LMCC20   ,LN923
      USE YOMGEM   , ONLY : NSTAGP   ,RSTRET
      USE YOMGC    , ONLY : GELAM    ,GELAT
      USE YOMCST   , ONLY : RPI
      USE YOMCLA   , ONLY : NPNPP    ,NFLIS    ,NLISSR   ,FACZ0    ,
     &            FENVN    ,FENVS    ,FACE     ,QMAX     ,QMIN     ,
     &            HDIM     ,HMIN     ,XINCOC   ,QPOWER   ,QCONST   ,
     &            LNORO    ,LNLSM    ,LNEWORO  ,LNEWORO2 ,LKEYF
      USE YOMCLB   , ONLY : NPNPPB
      USE YOMCLC   , ONLY : NPNPPC
      USE YOMCLS   , ONLY : NPNPPS   ,NUVERS   ,XPCRIT
      USE YOMCLT   , ONLY : NPNPPT
      USE YOMCLP   , ONLY : NPNPPP
      USE YOMCLO   , ONLY : NPNPPO
      USE YOMCLR   , ONLY : NPNPPR
      USE YOMCLW   , ONLY : NPNPPW
      USE YOMCLI   , ONLY : LIEEE    ,LGLOBE   ,NPINT    ,NDATX    ,
     &            NDATY    ,NGLOBX   ,NGLOBY   ,ELONSW   ,ELATSW   ,
     &            ELONNE   ,ELATNE   ,EDLON    ,EDLAT    ,SVEG     ,
     &            SFCZ0    ,STR      ,SWR      ,NSLICE

#ifdef DOC
!**** *INCLI0*

!     PURPOSE.
!     --------

!     This routine prepares the calculation of model climatological constants.

!**   INTERFACE.
!     ----------

!     CALL INCLI0

!     METHOD.
!     -------

!     The parameters are read on *NULNAM* .Then the memory is allocated.
!     Finally, the active routine is called.

!     EXTERNALS.
!     ----------

!      VAL923
!      ALCLIA
!      INCLIA , EINCLIA , INCLIE
!      INCLIB , EINCLIB
!      INCLIC
!      INCLICM
!      INCLIS
!      INCLIT
!      INCLIP
!      INCLIO
!      INCLIR
!      INCLIS , INCLIS2
!      INRESS2
!      INCLIW
!      INTER0 , EINTER0
!      INCLI1 , EINCLI1
!      INCLI2 , EINCLI2
!      INCLI3 , EINCLI3
!      INCLI4 , EINCLI4
!      INCLI5 , EINCLI5
!      INCLI6 , EINCLI6

!     AUTHORS.
!     --------

!       M. DEQUE   1 FEB 91.

!     MODIFICATIONS.
!     --------------

!      M. Deque     : 92-10-01 Inclusion of all climatic routines
!      R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!      R. EL Khatib : 93-05-13 Defaults values for NPNPP or when stretching
!      Y. Bouteloup : 93-08-26 New cost function controled by LNEWORO
!      R. EL Khatib : 94-03-08 comdecks YOMCLA, YOMCLB, YOMCLC,
!                              YOMCLS, YOMCLT, YOMCLP, YOMCLO
!      M. Deque     : 94-08-26 comdeck YOMCLR
!      P. Le Moigne : 95-01-18 New cost function controled by LNEWORO2
!      P. Le Moigne : 95-01-18 comdeck YOMCLA: key LKEYF to activate
!                              spectral fit of orog. in LAM case.
!      M. Deque     : 95-01-02 comdeck YOMCLW and new INCLIS/INRESS
!      P. Le Moigne : 95-10-11 comdeck YOMCLA: key LNLSM to import
!                              new land sea mask.
!      R. EL Khatib : 96-04-01 Set-up defaults controled by LECMWF+LMPHYS
!      D. Giard     : 97-03-13 New 923 (LN923=.T., calls to (E)INCLIn, n=1-5)
!                              calls to INCLICM , (E)INTER0 , VAL923
!      D. Giard     : 97-09-12 call to (E)INCLI6
!      D. Giard     : 97-10-16 modifications for ALADIN, from Luc Gerard
!      D. Giard     : 97-10-24 call to INCLIE suppressed
!                              (INCLIE suppressed  by ECMWF)
!      D. Giard     : 98-11-03 check boundaries for Part 5 + new defaults
!      D. Giard     : 98-12-08 NAMCLI read by (E)INCLIB instead of NAMCLB

#endif

      IMPLICIT LOGICAL(L)

#include "namcla.h"
#include "namclb.h"
#include "namclc.h"
#include "namcls.h"
#include "namclt.h"
#include "namclp.h"
#include "namclo.h"
#include "namclr.h"
#include "namclw.h"
#include "namcli.h"

!     ------------------------------------------------------------------
!*
!     1. SET INITIAL VALUES.
!        -------------------


!        1.1 Set implicit default values

      ZEPS=1.E-12

!*** Set values for *COMMON* *YOMCLA*

!  NPNPP  : Size of the box for interpolation (odd, at least RSTRET*JPNAV/NDGL)
      NPNPP = 35
!  NFLIS  : Number of calls to LISLAP to smooth the roughness length
      NFLIS = 3
!  NLISSR : Number of calls to ELISLAP to smooth the orography (LAM case)
      NLISSR = 0
!  Parameters for fitted orography
!  FACZ0  : Scaling factor for the orographic part of Z0 ;CV=1. OM=0.42
!  FENVN  : Factor for the envelope orography on pole of interest.
!           CV=0. OM=SQRT(2.)
!  FENVS  : Factor for the envelope orography on the antipode of the pole of
!           interest. CV=0. OM=0.
!  FACE   : Enhancement factor CV=1. OM > 1.
!           This factor allows to increase the weight in the area of interest
!           to fit the spectral orography (See INIPZ)
!  XINCOC : Weight multiplicator over ocean in the orography optimization
      FACZ0 = 1.
      FENVN = 0.
      FENVS = 0.
      FACE  = 1.
      XINCOC= 5.
!  LNORO  : Key for reading a new orography on a separate file
      LNORO = .FALSE.
!  LNLSM  : Key for reading a new land-sea mask on a separate file
      LNLSM = .FALSE.
!  LKEYF  : Key for spectral fit on the orography, only in LAM case
      LKEYF = .TRUE.
!  Parameters for new fitted orography
!  LNEWORO : Switch to the new cost function
!  QMAX    : Max of P in X**P
!  QMIN    : Min ------------
!  HDIM    : Reference hight
!  HMIN    : Land/Sea Hight factor
      LNEWORO = .FALSE.
      QMAX    = 4.
      QMIN    = 2.
      HDIM    = 1.
      HMIN    = 150.
!  Parameters for second new fitted orography
!  LNEWORO2: Switch to the new cost function
!  QPOWER  : Exponent used in the minimisation function and its gradient
!  QCONST  : Constant                     "                    "
      LNEWORO2= .FALSE.
      QPOWER  = 3.5
      QCONST  = 0.3

!*** Set values for *COMMON* *YOMCLB*
!  NPNPPB: Size of the box for interpolation (odd, at least RSTRET*JPLAT/NDGL)
      NPNPPB = 1

!*** Set values for *COMMON* *YOMCLC*
!  NPNPPC: Size of the box for interpolation (odd, at least RSTRET*JPLHS/NDGL)
      NPNPPC = 7

!*** Set values for *COMMON* *YOMCLS*
!  NPNPPS: Size of the box for interpolation (odd, at least RSTRET*JPLAT/NDGL)
      NPNPPS = 3
!  XPCRIT: Pressure above which there is not information in the analysis
      XPCRIT = 0.
!  NUVERS: Number of the version used
      NUVERS = 1

!*** Set values for *COMMON* *YOMCLT*
!  NPNPPT: Size of the box for interpolation (odd, at least RSTRET*JPLAT/NDGL)
      NPNPPT = 7

!*** Set values for *COMMON* *YOMCLP*
!  NPNPPP: Size of the box for interpolation (odd, at least RSTRET*JPLAT/NDGL)
      NPNPPP = 11

!*** Set values for *COMMON* *YOMCLO*
!  NPNPPO: Size of the box for interpolation (odd, at least RSTRET*JPLAT/NDGL)
      NPNPPO = 7

!*** Set values for *COMMON* *YOMCLR*
!  NPNPPR: Size of the box for interpolation (odd, at least RSTRET*JPLAT/NDGL)
      NPNPPR = 1

!*** Set values for *COMMON* *YOMCLW*
!  NPNPPW: Size of the box for interpolation (odd, at least RSTRET*JPLAT/NDGL)
      NPNPPW = 3

!*** Set values for *COMMON* *YOMCLI* 
!  NPINT  : size of the interpolation box ; >= minimum computed by (E)INTER0
!  LIEEE  : if ieee format is used
!  LGLOBE : if global dataset
!  NDATX  : x-size of the dataset (longitude) 
!  NDATY  : y-size of the dataset (longitude) 
!  ELONSW , ELATSW , ELONNE , ELATNE : for a local dataset (INCLI5)
!           latitudes and longitudes of the SW and NE corners (in degrees) 
!  EDLON , EDLAT  : resolution of the dataset (in degrees)       - local
!  NGLOBX, NGLOBY : corresponding numbers of points on the globe - local
!  SVEG   : threshold for significant vegetation cover 
!  SFCZ0  : scaling factor for the secondary part of z0 (urban., veget.)
!  STR    : threshold for temperature-RTT in presence of snow ((E)INCLI6)
!  SWR    : threshold for mean moisture   in presence of snow ((E)INCLI6)
!  NSLICE : number of packet used to slice the domain (aladin only)
      LIEEE  = .TRUE.
      LGLOBE = .TRUE.
      NPINT = 1
      NDATX = 1
      NDATY = 1
      ELONSW =   0.
      ELATSW = -90.
      ELONNE = 360.
      ELATNE =  90.
      EDLON = 360.
      EDLAT = 180.
      NGLOBX= 1
      NGLOBY= 1
      SVEG = 0.02
      SFCZ0= 1.
      STR=5.00
      SWR=0.02
      NSLICE=1
      IF (.NOT.LSOLV) SVEG = 0. 
!  Set variables in YOMCLI which are not in namelist
      CALL VAL923(LSOLV)
 
!        1.2 Modify default values according to LECMWF and YOMMCC


!*** Old 923 - YOMCLA
      IF (LMCC11 .AND. (.NOT.LECMWF)) THEN
        IF (LELAM) THEN
          CALL EINTER0(2*JPNAV,JPNAV,NPNPP)
        ELSE
          CALL INTER0(NDGL,NDLON,JPNAV,2*JPNAV,RSTRET,NPNPP)
          IF (ABS(RSTRET-1.).GT.ZEPS) THEN
            FENVN=1.414
            FACE=6.
          ENDIF
        ENDIF
      ENDIF

!*** New 923 - YOMCLI
      IF (LN923 .OR. LMCC12) THEN 
        IF (LMCC12) THEN
          LIEEE =.TRUE.
          NDATX =  2
          NDATY = 64
        ELSEIF (N923 .EQ. 1) THEN
          LIEEE =.TRUE.
          NDATX = 8640
          NDATY = 4320
        ELSEIF (N923 .EQ. 2) THEN
          IF (LSOLV) THEN
            LIEEE =.TRUE.
            NDATX = 360
            NDATY = 180
          ELSE
            LIEEE =.FALSE.
            NDATX = 432
            NDATY = 216
          ENDIF
        ELSEIF (N923 .EQ. 3) THEN
          LIEEE =.TRUE.
          NDATX = 432
          NDATY = 216
        ELSEIF (N923 .EQ. 4) THEN
          LIEEE =.TRUE.
          NDATX = 360
          NDATY = 180
        ELSE IF (N923 .EQ. 6) THEN
          LIEEE =.TRUE.
          NDATX = 240
          NDATY = 120
        ENDIF
        NGLOBX = NDATX
        NGLOBY = NDATY
        EDLON = 360./REAL(NDATX)
        EDLAT = 180./REAL(NDATY)
        IF (LELAM) THEN
          CALL EINTER0(NGLOBX,NGLOBY,NPINT)
        ELSE
          CALL INTER0(NDGL,NDLON,NGLOBY,NGLOBX,RSTRET,NPINT)
        ENDIF
        IF (N923 .EQ. 5) THEN
          LGLOBE=.FALSE.
          LIEEE =.TRUE.
          NPINT = 1
          NDATX = 860
          NDATY = 420
          ELONSW = -25.0
          ELATSW =  30.0
          EDLON = 0.1
          EDLAT = 0.1
          ELONNE = ELONSW + EDLON*NDATX
          ELATNE = ELATSW + EDLAT*NDATY
          NGLOBX = NINT(360./EDLON)
          NGLOBY = NINT(180./EDLAT)
        ENDIF
      ENDIF

!        1.3 Read namelists (old 923)

      IF(LMCC11)THEN
        CALL POSNAM(NULNAM,'NAMCLA')
        READ(NULNAM,NAMCLA)
        WRITE (UNIT=NULOUT,FMT='('' COMMON YOMCLA''/
     &   '' NPNPP'',I3,'' FACZ0'',F6.3,'' FENVN'',F6.3,
     &   '' FENVS'',F6.3,'' FACE'',F6.3,'' NFLIS'',I2/
     &   '' LNEWORO '',L2,'' QMAX '',F6.1,'' QMIN'',F6.1,'' HDIM''
     &   ,F6.2,'' HMIN'',F6.0/
     &   '' COMMON YOMCL2''/'' LNORO '',L2,'' XINCOC '',F8.3/
     &   '' COMMON YOMCL3''/'' LNEWORO2 '',L2,'' QPOWER '',F6.3,
     &   '' QCONST '',F6.3/
     &   '' COMMON YEMFIT''/'' LKEYF '',L2/
     &   '' COMMON YOMCL4''/'' LNLSM '',L2)')
     &   NPNPP,FACZ0,FENVN,FENVS,FACE,NFLIS
     &   ,LNEWORO,QMAX,QMIN,HDIM,HMIN,LNORO,XINCOC
     &   ,LNEWORO2,QPOWER,QCONST
     &   ,LKEYF,LNLSM
      ENDIF
      IF(LMCC13)THEN
        CALL POSNAM(NULNAM,'NAMCLC')
        READ(NULNAM,NAMCLC)
        WRITE (UNIT=NULOUT,FMT='('' COMMON YOMCLC''/
     &   '' NPNPP'',I3)')
     &   NPNPPC
      ENDIF
      IF(LMCC14.OR.LMCC15)THEN
        CALL POSNAM(NULNAM,'NAMCLS')
        READ(NULNAM,NAMCLS)
        WRITE (UNIT=NULOUT,FMT='('' COMMON YOMCLS''/
     &   '' NPNPPS'',I3,'' XPCRIT'',F10.0,'' NUVERS'',I2)')
     &   NPNPPS,XPCRIT,NUVERS
      ENDIF
      IF(LMCC16)THEN
        CALL POSNAM(NULNAM,'NAMCLT')
        READ(NULNAM,NAMCLT)
        WRITE (UNIT=NULOUT,FMT='('' COMMON YOMCLT''/
     &   '' NPNPP'',I3)')
     &   NPNPPT
      ENDIF
      IF(LMCC17)THEN
        CALL POSNAM(NULNAM,'NAMCLP')
        READ(NULNAM,NAMCLP)
        WRITE (UNIT=NULOUT,FMT='('' COMMON YOMCLP''/
     &   '' NPNPP'',I3)')
     &   NPNPPP
      ENDIF
      IF(LMCC18)THEN
        CALL POSNAM(NULNAM,'NAMCLO')
        READ(NULNAM,NAMCLO)
        WRITE (UNIT=NULOUT,FMT='('' COMMON YOMCLO''/
     &   '' NPNPO'',I3)')
     &   NPNPPO
      ENDIF
      IF(LMCC19)THEN
        CALL POSNAM(NULNAM,'NAMCLR')
        READ(NULNAM,NAMCLR)
        WRITE (UNIT=NULOUT,FMT='('' COMMON YOMCLR''/
     &   '' NPNPR'',I3)')
     &   NPNPPR
      ENDIF
      IF(LMCC20)THEN
        CALL POSNAM(NULNAM,'NAMCLW')
        READ(NULNAM,NAMCLW)
        WRITE (UNIT=NULOUT,FMT='('' COMMON YOMCLW''/
     &   '' NPNPPW'',I3)')
     &   NPNPPW
      ENDIF

!        1.4 Read namelists (new 923) and modify YOMCLI accordingly

      IF (LN923 .OR. LMCC12) THEN

        CALL POSNAM(NULNAM,'NAMCLI')
        READ(NULNAM,NAMCLI)
 
!*** Miscellaneous
        STR=MAX(0.,STR)
        SWR=MAX(0.,MIN(1.,SWR))

!*** Resolution
        NDATX= MAX(NDATX,1) 
        NDATY= MAX(NDATY,1) 
!  Global dataset (described by NDAT-X/Y)
        IF (LGLOBE) THEN
          NGLOBX = NDATX
          NGLOBY = NDATY
          EDLON = 360./REAL(NDATX)
          EDLAT = 180./REAL(NDATY)
          ELONSW =   0.
          ELATSW = -90.
          ELONNE = 360.
          ELATNE =  90.
!  Local dataset (described by NDAT-X/Y, ELON-SW/NE, ELAT-SW/NE)
        ELSE
          EDLON = (ELONNE-ELONSW)/REAL(NDATX)
          EDLAT = (ELATNE-ELATSW)/REAL(NDATY)
          IF (EDLON.LE.ZEPS .OR. EDLAT.LE.ZEPS) 
     &      CALL ABOR1(' PROBLEM WITH LOCAL DATASET CORNERS')
          IF (EDLON.GE.360. .AND. EDLAT.GE.180.) 
     &      CALL ABOR1(' GLOBAL DATASET DECLARED AS LOCAL ?')
          NGLOBX = NINT(360./EDLON)
          NGLOBY = NINT(180./EDLAT)
        ENDIF

!*** Size of interpolation box
!  Minimum size, as a function of model geometry and data resolution
        IPINT = 1
        IF (LELAM) THEN
          CALL EINTER0(NGLOBX,NGLOBY,IPINT)
        ELSE
          CALL INTER0(NDGL,NDLON,NGLOBY,NGLOBX,RSTRET,IPINT)
        ENDIF
!  Control (NPINT must be odd and at least IPINT)
        NPINT = (NPINT/2)*2+1
        NPINT = MAX(IPINT,NPINT)

!*** Control of boundaries
!  ALADIN
        IF (LELAM .AND. .NOT.LGLOBE) THEN
          IDINT= NPINT/2
          ZCV = 180./RPI
!  Latitude boundary
          ZLATN = 0.
          ZLATS = RPI
          DO J=NDLUN,NDLUX
            ZLATN = MAX(ZLATN,(GELAT(J+NSTAGP(NDGUX))))
            ZLATS = MIN(ZLATS,(GELAT(J+NSTAGP(NDGUN))))
          ENDDO
          ZLATN = ZLATN*ZCV + (IDINT+1)*EDLAT
          ZLATS = ZLATS*ZCV - (IDINT+1)*EDLAT
          IF (N923.EQ.5) THEN
            IF (ELATSW .GE. ZLATN) THEN
              WRITE(UNIT=NULOUT,FMT='(''BAD POSITION OF DATASET :'',
     &        '' ELATSW ='',F8.2,'' >'',F8.2,'' (dg)'')') ELATSW,ZLATN
              RETURN
            ENDIF
            IF (ELATNE .LE. ZLATS) THEN
              WRITE(UNIT=NULOUT,FMT='(''BAD POSITION OF DATASET :'',
     &        '' ELATNE ='',F8.2,'' <'',F8.2,'' (dg)'')') ELATNE,ZLATS
              RETURN
            ENDIF
          ELSE
            IF (ELATSW .GT. ZLATS) THEN
              WRITE(UNIT=NULOUT,FMT='(''BAD POSITION OF DATASET :'',
     &        '' ELATSW ='',F8.2,'' >'',F8.2,'' (dg)'')') ELATSW,ZLATS
              CALL ABOR1('INCLI0')
            ENDIF
            IF (ELATNE .LT. ZLATN) THEN
              WRITE(UNIT=NULOUT,FMT='(''BAD POSITION OF DATASET :'',
     &        '' ELATNE ='',F8.2,'' <'',F8.2,'' (dg)'')') ELATNE,ZLATN
              CALL ABOR1('INCLI0')
            ENDIF
          ENDIF
!  Longitude boundary
          ZX = 1./MAX(ZEPS, SIN(RPI-MAX(ABS(ZLATN),ABS(ZLATS))/ZCV))
          IX = MIN(NGLOBX/4,INT(ZX))
          ZLONW = GELAM(    1+NSTAGP(NDGUX))*ZCV
          ZLONE = GELAM(NDLUX+NSTAGP(NDGUX))*ZCV
          ZLONW = ZLONW-(1.-SIGN(1.,180.-ZLONW))*180.
          ZLONE = ZLONE-(1.-SIGN(1.,180.-ZLONE))*180.
          ZLONW = ZLONW - (IX+IDINT)*EDLON
          ZLONE = ZLONE + (IX+IDINT)*EDLON
          IF (N923.EQ.5) THEN
            IF (ELONSW .GE. ZLONE) THEN
              WRITE(UNIT=NULOUT,FMT='(''BAD POSITION OF DATASET :'',
     &        '' ELONSW ='',F8.2,'' >'',F8.2,'' (dg)'')') ELONSW,ZLONE
              RETURN
            ENDIF
            IF (ELONNE .LE. ZLONW) THEN
              WRITE(UNIT=NULOUT,FMT='(''BAD POSITION OF DATASET :'',
     &        '' ELONNE ='',F8.2,'' <'',F8.2,'' (dg)'')') ELONNE,ZLONW
              RETURN
            ENDIF
          ELSE
            IF (ELONSW .GT. ZLONW) THEN
              WRITE(UNIT=NULOUT,FMT='(''BAD POSITION OF DATASET :'',
     &        '' ELONSW ='',F8.2,'' >'',F8.2,'' (dg)'')') ELONSW,ZLONW
              CALL ABOR1('INCLI0')
            ENDIF
            IF (ELONNE .LT. ZLONE) THEN
              WRITE(UNIT=NULOUT,FMT='(''BAD POSITION OF DATASET :'',
     &        '' ELONNE ='',F8.2,'' <'',F8.2,'' (dg)'')') ELONNE,ZLONE
              CALL ABOR1('INCLI0')
            ENDIF
          ENDIF
        ENDIF
!  ARPEGE
        IF (.NOT.LELAM .AND. .NOT.LGLOBE .AND. N923.NE.5) THEN
          CALL ABOR1(' GLOBAL DATASETS REQUIRED')
        ENDIF

!*** Listing
!  Dataset description
        WRITE(UNIT=NULOUT,FMT='('' COMMON YOMCLI''/
     &  '' LIEEE='',L2,'' LGLOBE='',L2,'' NDATX='',I4,'' NDATY='',I4,
     &  '' NPINT='',I3,'' EDLON (dg)='',F5.2,'' EDLAT (dg)='',F5.2,
     &  '' SVEG ='',F5.2,'' SFCZ0 ='',F5.2,
     &  '' STR ='',F3.0,''K  SWR ='',F3.2,
     &  '' NSLICE ='',I4)')
     &  LIEEE,LGLOBE,NDATX,NDATY,NPINT,EDLON,EDLAT,SVEG,SFCZ0,STR,SWR,
     &  NSLICE
        IF (.NOT.LGLOBE) THEN
          WRITE(UNIT=NULOUT,FMT='(
     &    '' ELATSW (dg)='',F8.2,'' ELONSW (dg)='',F8.2,
     &    '' ELATNE (dg)='',F8.2,'' ELONNE (dg)='',F8.2,
     &    '' NGLOBX='',I5,'' NGLOBY='',I5)')
     &    ELATSW,ELONSW,ELATNE,ELONNE,NGLOBX,NGLOBY
        ENDIF
!  Topography description (if required)
        IF (N923.EQ.1) THEN
          IF (ABS(RSTRET-1.).GT.ZEPS .AND. .NOT.LELAM) THEN
            FENVN=1.414
            FACE=6.
          ENDIF
          CALL POSNAM(NULNAM,'NAMCLA')
          READ(NULNAM,NAMCLA)
          WRITE(UNIT=NULOUT,FMT='('' COMMON YOMCLA''/
     &    '' NPNPP'',I3,'' FACZ0'',F6.3,'' FENVN'',F6.3,
     &    '' FENVS'',F6.3,'' FACE'',F6.3,'' NFLIS'',I2/
     &    '' LNORO '',L2,'' LNLSM '',L2,'' XINCOC '',F8.3/
     &    '' LNEWORO '',L2,'' QMAX '',F6.1,'' QMIN'',F6.1,
     &    '' HDIM'',F6.2,'' HMIN'',F6.0/
     &    '' LNEWORO2 '',L2,'' QPOWER '',F6.3,'' QCONST '',F6.3/
     &    '' LKEYF '',L2//)')
     &    NPNPP,FACZ0,FENVN,FENVS,FACE,NFLIS,LNORO,LNLSM,XINCOC,
     &    LNEWORO,QMAX,QMIN,HDIM,HMIN,LNEWORO2,QPOWER,QCONST,LKEYF
        ENDIF
      ENDIF

!*       1.5   MEMORY ALLOCATION

      IF ( LMCC11 .OR. (LN923.AND.N923.EQ.1) .OR. LMCC12 ) THEN
        CALL ALCLIA
      ENDIF

!     ------------------------------------------------------------------
!*
!     2  ACTIVE CALCULATION.
!        -------------------

!*       2.1   NEW C923

      IF (LN923) THEN
!  TOPOGRAPHY
        IF (N923.EQ.1) THEN
          IF (LELAM) THEN
            CALL EINCLI1
          ELSE
            CALL INCLI1
          ENDIF
        ENDIF
!  FIXED FIELDS
        IF (N923.EQ.2) THEN
          IF (LELAM) THEN
            CALL EINCLI2
          ELSE
            CALL INCLI2
          ENDIF
        ENDIF
!  RELAXATION SOIL TEMPERATURE AND MOISTURE
        IF (N923.EQ.3) THEN
          IF (LELAM) THEN
            CALL EINCLI3
          ELSE
            CALL INCLI3
          ENDIF
        ENDIF
!  OTHER MONTHLY VARYING FIELDS - VEGETATION
        IF (N923.EQ.4) THEN
          IF (LELAM) THEN
            CALL EINCLI4
          ELSE
            CALL INCLI4
          ENDIF
        ENDIF
!  LOCAL MODIFICATION OF FIELDS
        IF (N923.EQ.5) THEN
          IF (LELAM) THEN
            CALL EINCLI5
          ELSE
            CALL INCLI5
          ENDIF
        ENDIF
!  NEW CLIMATOLOGY
        IF (N923.EQ.6) THEN
          IF (LELAM) THEN
            CALL EINCLI6
          ELSE
            CALL INCLI6
          ENDIF
        ENDIF

!*       2.2   OLD C923

      ELSE
!  BASIC CLIMATOLOGY
        IF (LMCC11) THEN
          IF (LELAM) THEN
            CALL EINCLIA
          ELSE
            CALL INCLIA
          ENDIF
        ENDIF
!  OZONE PARAMETERIZATION
        IF (LMCC12) THEN
          IF (LELAM) THEN
            CALL EINCLIB
          ELSE
            CALL INCLIB
          ENDIF
        ENDIF
!  VEGETATION
        IF (LMCC13) THEN
          CALL INCLIC
        ENDIF
!  VEGETATION (LOCAL DATASETS)
        IF (LMCC13M) THEN
          CALL INCLICM
        ENDIF
!  STRATOSPHERIC CLIMATOLOGY
        IF (LMCC14) THEN
          IF (NUVERS.EQ.1) THEN
            CALL INCLIS
          ENDIF
          IF (NUVERS.EQ.2) THEN
            CALL INCLIS2
          ENDIF
        ENDIF
!  STRATOSPHERIC EXTRAPOLATION
        IF (LMCC15) THEN
          CALL INRESS2
        ENDIF
!  AMIP SEA SURFACE TEMPERATURES
        IF (LMCC16) THEN
          CALL INCLIT
        ENDIF
!  ANALYZED SST ANOMALIES
        IF (LMCC17) THEN
          CALL INCLIP
        ENDIF
!  ANALYZED OZONE FIELDS
        IF (LMCC18) THEN
          CALL INCLIO
        ENDIF
!  AEROSOLS
        IF (LMCC19) THEN
          CALL INCLIR
        ENDIF
!  SURFACE TEMPERATURE AND MOISTURE
        IF (LMCC20) THEN
          CALL INCLIW
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE INCLI0
