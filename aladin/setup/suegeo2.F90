SUBROUTINE SUEGEO2(PGM,PGNORX,PGNORY,PGELAM,PGELAT)

!**** *SUEGEO2*  - Initialize geometry parameters

!     Purpose.
!     --------
!           Initialize geometry and biperiodicisation keys

!**   Interface.
!     ----------
!        *CALL* *SUEGEO2

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        COMMON YEMGEO

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        removed: EGGX   -  initialize ALADIN geometry

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Original : 92-02-24

!        Radmila Bubnova 92-07-04: Separation of horizontal and
!                                  vertical parts.
!        Radmila Bubnova 92-09-24: Set up biperiodicisation keys
!        Radmila Bubnova 95-02-03: Some corrections and cleaning
!        Modified  95-06-01 :  F90
!        Radmila Bubnova 96-02-08: New geometrical comdeck yemgsl
!        Modified        96-06-06: L.D. ->AL06
!        Modified        96-11-22: M.E. phasing with cy15t4
!        Modified PLM    96-11-22: phasing with cy16t1
!        Modified : 98-07-22 P. Le Moigne (use NDSUR1 for extra longitudes)
!        Modified 99-10-22 by G. Radnoti: options LRETCFOU, LWRTCFOU.
!        Modified 00-02-02 by D. Giard : suppress useless local arrays
!        Modified 00-04-19 by J. Vivoda: zero coriolis for 2d plane model
!        Modified 00-10-24 by M. Szczech: no conditions for arrays allocation 
!        Modified 01-03-14 M. Szczech: Phasing ->AL15 ( + no more lmessp)
!        Modified 01-03-23 M. Janousek: Move of CALL EGGX to SUEGEO1
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDLUNL   ,NDLUXL   ,NDGL     ,NDGLG    ,&
            &NDGSAG   ,NDGENG   ,NDGENL   ,&
            &NDLON    ,NDLSUR   ,NDLSM    ,NDGUNG   ,&
            &NDGUXG   ,NDLUNG   ,NDLUXG   ,NDSUR1   ,NTCMAX   ,&
	    &NSMAX    ,NMSMAX
USE YEMDIM   , ONLY : NGALEF
USE YOMGEM   , ONLY : RCOLON   ,RSILON   ,RINDX    ,RINDY    ,&
            &RATATH   ,RATATX   ,REFLCAPE ,REFLKUO ,&
            &NLOEN    ,NMEN     ,NMENG    ,&
            &NSTAGP   ,NESTAGP  ,NSTTYP   ,NHTYP    ,&
            &NGPTOT   ,NBDYSZ   ,NBDYSZG  ,NBEEGP   ,NBNEGP   ,&
            &RMUCEN   ,RLOCEN   ,RSTRET   ,RNLGINC  ,NMENTC   ,&
            &NTSTAGP
USE YEMGEO   , ONLY : LMAP
USE YEMBICU  , ONLY : EALFA
USE YOMCT0   , ONLY : LNHDYN   ,LRPLANE  ,LOUTPUT   ,&
            &LRETC    ,LWRTC   ,LRETCFOU ,LWRTCFOU  
USE YOMLUN   , ONLY : NULOUT
USE YOMLEG   , ONLY : RMU      ,RSQM2    ,RLATIG
USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA
USE YOMGC    , ONLY : RCORI    ,GEMU     ,GSQM2    ,GELAM    ,&
            &GELAT    ,GECLO    ,GESLO    ,GM       ,GOMVRL   ,&
            &GOMVRM   ,GNORDL   ,GNORDM   ,OROG     ,OROGL    ,&
            &OROGM    ,OROGLL   ,OROGMM   ,OROGLM   ,GAW, NGPLAT, &
            &NUNIQUEGP
USE YOMMP    , ONLY : MYSETA   ,MYSETB   ,NPTRLS   ,NSTA     ,&
            &NONL     ,MYLATS   ,NPTRFLOFF,NFRSTLAT ,NLSTLAT 


IMPLICIT NONE


INTEGER_M :: INDGLL
REAL_B,INTENT(IN) :: PGELAT(0:NDLSUR,NDGSAG:NDGENG),&
     &PGELAM(0:NDLSUR,NDGSAG:NDGENG),&
     &PGNORX(0:NDLSUR,NDGSAG:NDGENG),&
     &PGNORY(0:NDLSUR,NDGSAG:NDGENG),&
     &PGM   (0:NDLSUR,NDGSAG:NDGENG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IENDL, IENDLAT, IENDLON, IEROF, IGLG, IGLGLO,&
             &IROF, IROFT,  ISTAL, ISTALAT, ISTLAT, &
             &ISTLON, JGL, JLON, JM

!     LOCAL REAL SCALARS
REAL_B :: ZCORI

!     ------------------------------------------------------------------

!       Initialisation


!*       2.1  Initialize NLOEN AND NMEN
!             -------------------------


ISTAL=1
IENDL=NDGENL
INDGLL=NLSTLAT(MYSETA)+1-NFRSTLAT(MYSETA)

DO JGL=ISTAL,IENDL
  IGLGLO = NPTRLS(MYSETA)+JGL-1
  NLOEN(JGL)=NONL(IGLGLO,MYSETB)
  NMEN (JGL)=NMENG(IGLGLO)
ENDDO
IF (LRETC.OR.LWRTC) THEN
  DO JGL=ISTAL,IENDL
    NMENTC(JGL)=MIN(NMENG(IGLGLO),NTCMAX)
  ENDDO
ENDIF
IF (LRETCFOU.OR.LWRTCFOU) THEN
  DO JGL=ISTAL,INDGLL
    NMENTC(JGL)=MIN(NMENG(IGLGLO),NTCMAX)
  ENDDO
ENDIF

!*       2.1    Print NLOEN, NMEN

IF (LOUTPUT) THEN

  WRITE(UNIT=NULOUT,FMT='(''(JGL,NLOEN,NMEN) '')')
  WRITE(UNIT=NULOUT,FMT='(8(1X,''('',I4,I4,I4,'')''))')&
   &(JGL,NLOEN(JGL),NMEN(JGL),JGL=ISTAL,IENDL)
ENDIF

!     ------------------------------------------------------------------


!    ALLOCATE AND COMPUTE START POSITION OF LATITUDES IN GRID POINT
!    ARRAYS LIKE RATATH

ISTALAT=1
IENDLAT=NDGENL

ALLOCATE(NSTAGP(ISTALAT:IENDLAT))
WRITE(NULOUT,9990) 'NSTAGP   ',SIZE(NSTAGP ),SHAPE(NSTAGP )
ALLOCATE(NESTAGP(ISTALAT:IENDLAT))
WRITE(NULOUT,9990) 'NESTAGP   ',SIZE(NESTAGP ),SHAPE(NESTAGP )
ALLOCATE(NTSTAGP(ISTALAT:IENDLAT))
WRITE(NULOUT,9990) 'NTSTAGP   ',SIZE(NTSTAGP ),SHAPE(NTSTAGP )

IROF=1
IEROF=1
NBNEGP=0
NBEEGP=0

  DO JGL=ISTALAT,IENDLAT
    IGLG=MYLATS(JGL)
    IF (NONL(NPTRFLOFF+JGL,MYSETB) > 0) THEN
      NSTAGP(JGL)=IROF
      IF (IGLG <= NDGUXG) THEN
        IROF=IROF+NDLUXL(NPTRFLOFF+JGL,MYSETB)-NDLUNL(NPTRFLOFF+JGL,MYSETB)+1
      ELSE
        IROF=IROF+NONL(NPTRFLOFF+JGL,MYSETB)
        NBNEGP=NBNEGP+NONL(NPTRFLOFF+JGL,MYSETB)
      ENDIF
    ELSE
      NSTAGP(JGL)=0
    ENDIF
  ENDDO
  DO JGL=ISTALAT,IENDLAT
    IGLG=MYLATS(JGL)
    IF (NONL(NPTRFLOFF+JGL,MYSETB) > 0) THEN
      IF (IGLG <= NDGUXG) THEN
        NESTAGP(JGL)=IROF+IEROF-1
        IEROF=IEROF+NDLON-NDLUXG
        NBEEGP=NBEEGP+NDLON-NDLUXG
      ELSE
        NESTAGP(JGL)=0
      ENDIF
    ELSE
      NESTAGP(JGL)=0
    ENDIF
  ENDDO
  IROFT=1
  DO JGL=ISTALAT,IENDLAT
    IGLG=MYLATS(JGL)
    IF (NONL(NPTRFLOFF+JGL,MYSETB) > 0) THEN
      NTSTAGP(JGL)=IROFT
        IROFT=IROFT+NONL(NPTRFLOFF+JGL,MYSETB)
    ELSE
      NTSTAGP(JGL)=0
    ENDIF
  ENDDO

NBDYSZ=IROF+IEROF-2
NBDYSZG=NDLSUR*NDGLG

IF (LOUTPUT) THEN
  WRITE(UNIT=NULOUT,FMT='('' NSTAGP'')')
  WRITE(UNIT=NULOUT,FMT='(24(1X,I4))')(NSTAGP(JGL),JGL=ISTALAT,IENDLAT)
  WRITE(UNIT=NULOUT,FMT='('' NESTAGP'')')
  WRITE(UNIT=NULOUT,FMT='(24(1X,I4))')(NESTAGP(JGL),JGL=ISTALAT,IENDLAT)
  WRITE(UNIT=NULOUT,FMT='('' NBDYSZ'')')
  WRITE(UNIT=NULOUT,FMT='(1X,I5)') NBDYSZ
  WRITE(UNIT=NULOUT,FMT='('' NBDYSZG'')')
  WRITE(UNIT=NULOUT,FMT='(1X,I5)') NBDYSZG
ENDIF

!     ------------------------------------------------------------------

!*       4.   Initialize part of YOMGC and YEMGEO for Arpege-Aladin
!             -----------------------------------------------------

!*       4.1.    ALLOCATE ARRAYS
!              ---------------
ALLOCATE(RCORI  (NBDYSZ))
WRITE(NULOUT,9990) 'RCORI    ',SIZE(RCORI    ),SHAPE(RCORI    )
ALLOCATE(GEMU   (NBDYSZ))
WRITE(NULOUT,9990) 'GEMU     ',SIZE(GEMU     ),SHAPE(GEMU     )
ALLOCATE(GSQM2  (NBDYSZ))
WRITE(NULOUT,9990) 'GSQM2    ',SIZE(GSQM2    ),SHAPE(GSQM2    )
ALLOCATE(GELAM  (NBDYSZ))
WRITE(NULOUT,9990) 'GELAM    ',SIZE(GELAM    ),SHAPE(GELAM    )
ALLOCATE(GELAT  (NBDYSZ))
WRITE(NULOUT,9990) 'GELAT    ',SIZE(GELAT    ),SHAPE(GELAT    )
ALLOCATE(GECLO  (NBDYSZ))
WRITE(NULOUT,9990) 'GECLO    ',SIZE(GECLO    ),SHAPE(GECLO    )
ALLOCATE(GESLO  (NBDYSZ))
WRITE(NULOUT,9990) 'GESLO    ',SIZE(GESLO    ),SHAPE(GESLO    )
ALLOCATE(GM     (NBDYSZ))
WRITE(NULOUT,9990) 'GM       ',SIZE(GM       ),SHAPE(GM       )
ALLOCATE(NUNIQUEGP(NBDYSZ))
WRITE(NULOUT,9990) 'NUNIQUEGP  ',SIZE(NUNIQUEGP  ),SHAPE(NUNIQUEGP  )
ALLOCATE(GOMVRL (NBDYSZ))
WRITE(NULOUT,9990) 'GOMVRL   ',SIZE(GOMVRL   ),SHAPE(GOMVRL   )
ALLOCATE(GOMVRM (NBDYSZ))
WRITE(NULOUT,9990) 'GOMVRM   ',SIZE(GOMVRM   ),SHAPE(GOMVRM   )
ALLOCATE(GNORDL (NBDYSZ))
WRITE(NULOUT,9990) 'GNORDL   ',SIZE(GNORDL   ),SHAPE(GNORDL   )
ALLOCATE(GNORDM (NBDYSZ))
WRITE(NULOUT,9990) 'GNORDM   ',SIZE(GNORDM   ),SHAPE(GNORDM   )
ALLOCATE(GAW (NBDYSZ))
WRITE(NULOUT,9990) 'GAW   ',SIZE(GAW   ),SHAPE(GAW   )
ALLOCATE(NGPLAT (NBDYSZ))
WRITE(NULOUT,9990) 'NGPLAT   ',SIZE(NGPLAT   ),SHAPE(NGPLAT   )

!*        ALLOCATE SPACE FOR AND INITIALIZE CURVATURE TERMS RATATH, RATATX
!         ----------------------------------------------------------------

ALLOCATE(RATATH (NBDYSZ))
WRITE(NULOUT,9990) 'RATATH   ',SIZE(RATATH   ),SHAPE(RATATH   )
ALLOCATE(RATATX (NBDYSZ))
WRITE(NULOUT,9990) 'RATATX   ',SIZE(RATATX   ),SHAPE(RATATX   )
ALLOCATE(RSQM2 (NBDYSZ))
WRITE(NULOUT,9990) 'RSQM2    ',SIZE(RSQM2    ),SHAPE(RSQM2    )
ALLOCATE(RCOLON (NBDYSZ))
WRITE(NULOUT,9990) 'RCOLON   ',SIZE(RCOLON   ),SHAPE(RCOLON   )
ALLOCATE(RSILON (NBDYSZ))
WRITE(NULOUT,9990) 'RSILON   ',SIZE(RSILON   ),SHAPE(RSILON   )

ALLOCATE(RINDX  (NBDYSZ))
WRITE(NULOUT,9990) 'RINDX    ',SIZE(RINDX    ),SHAPE(RINDX    )
ALLOCATE(RINDY  (NBDYSZ))
WRITE(NULOUT,9990) 'RINDY    ',SIZE(RINDY    ),SHAPE(RINDY    )

ALLOCATE(OROG   (NBDYSZ))
WRITE(NULOUT,9990) 'OROG     ',SIZE(OROG     ),SHAPE(OROG     )
ALLOCATE(OROGL  (NBDYSZ))
WRITE(NULOUT,9990) 'OROGL    ',SIZE(OROGL    ),SHAPE(OROGL    )
ALLOCATE(OROGM  (NBDYSZ))
WRITE(NULOUT,9990) 'OROGM    ',SIZE(OROGM    ),SHAPE(OROGM    )
ALLOCATE(OROGLL (NBDYSZ))
WRITE(NULOUT,9990) 'OROGLL   ',SIZE(OROGLL   ),SHAPE(OROGLL   )
ALLOCATE(OROGMM (NBDYSZ))
WRITE(NULOUT,9990) 'OROGMM   ',SIZE(OROGMM   ),SHAPE(OROGMM   )
ALLOCATE(OROGLM (NBDYSZ))
WRITE(NULOUT,9990) 'OROGLM   ',SIZE(OROGLM   ),SHAPE(OROGLM   )
ALLOCATE(EALFA(NBDYSZ+1,NGALEF))
WRITE(NULOUT,9990) 'EALFA    ',SIZE(EALFA    ),SHAPE(EALFA    )

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

ISTLAT=1
IENDLAT=NDGENL

IF (LMAP) THEN

  ! Here CALL EGGX used to be before
  ! Now we only make the interface to DM-local fields here

  IROF=1
!$OMP PARALLEL DO PRIVATE(JGL,IGLG,ISTLON,IENDLON,IROF,JLON)
  DO JGL =ISTLAT,IENDLAT
    IGLG=MYLATS(JGL)
    ISTLON=NSTA(NPTRFLOFF+JGL,MYSETB)
    IENDLON=NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1

    DO JLON=ISTLON,IENDLON
      GELAT (IROF)=PGELAT    (JLON,IGLG)
      GELAM (IROF)=PGELAM    (JLON,IGLG)
      GNORDL(IROF)=PGNORX    (JLON,IGLG)
      GNORDM(IROF)=PGNORY    (JLON,IGLG)
      GM    (IROF)=PGM       (JLON,IGLG)
      NGPLAT(IROF)=IGLG
      NUNIQUEGP(IROF)=NDLON*(IGLG-1)+JLON
      IROF=IROF+1
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

ELSE

  !
  ! * zero coriolis for 2dplane model or
  ! * constant for 3d acamedic cases
  !
  IF( NSMAX==0 .OR. NMSMAX==0 )THEN
    ZCORI = 0.0
  ELSE
    ZCORI = _TWO_ * ROMEGA * SIN(RPI/4._JPRB)
  ENDIF

!$OMP PARALLEL DO PRIVATE(IROF)
  DO IROF=1,NBDYSZ
    GELAT (IROF)=RPI/4._JPRB
    GELAM (IROF)=_ZERO_
    GNORDL(IROF)=_ZERO_
    GNORDM(IROF)=_ONE_
    GM    (IROF)=_ONE_
    RCORI (IROF)=ZCORI
    GEMU  (IROF)=SIN(RPI/4._JPRB)
    GSQM2 (IROF)=GEMU(IROF)
    RCOLON(IROF)=_ONE_
    RSILON(IROF)=_ZERO_
    GESLO (IROF)=_ZERO_
    GECLO (IROF)=_ONE_
    GOMVRL(IROF)=_TWO_ * ROMEGA * RA * GSQM2(IROF)
    GOMVRM(IROF)=_ZERO_
    OROG  (IROF)=_ZERO_
    OROGL (IROF)=_ZERO_
    OROGM (IROF)=_ZERO_
    GAW   (IROF)=_ZERO_
    NUNIQUEGP(IROF)=0
    NGPLAT(IROF)=0
    IF(LNHDYN) THEN
      OROGLL(IROF)=_ZERO_
      OROGMM(IROF)=_ZERO_
      OROGLM(IROF)=_ZERO_
    ENDIF
  ENDDO
!$OMP END PARALLEL DO

ENDIF

IF (LRPLANE) THEN
  IROF=1
  DO JGL =ISTLAT,IENDLAT
    IGLG=MYLATS(JGL)
    ISTLON=NSTA(NPTRFLOFF+JGL,MYSETB)
    IENDLON=NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
    DO JLON=ISTLON,IENDLON
      RINDX (IROF)=REAL(JLON,JPRB)
      RINDY (IROF)=REAL(IGLG,JPRB)
      IROF=IROF+1
    ENDDO
  ENDDO
ENDIF

!     ---------------------------------------------------------------------

!*       5.    Fail-save variables of YOMLEG
!              -----------------------------

!     Initialisation of RLATIG because we need it in SUGRIB
!     Initialisation of RMU because we need it in SLCSET

RLATIG(:)=_ZERO_
RMU(:)=_ZERO_

IF (LOUTPUT) THEN
  WRITE(NULOUT,'('' FAILE - SAFE VARIABLES IN ALADIN: '')')
  WRITE(NULOUT,'('' RLATIG= '',E13.7,'' RMU= '',E13.7)')RLATIG(1), RMU(1)
ENDIF


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUEGEO2
