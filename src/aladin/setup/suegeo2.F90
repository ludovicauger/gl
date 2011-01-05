SUBROUTINE SUEGEO2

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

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
!        Modified 02-03-22 M. Jerczynski: removal of LRETC and LWRTC
!        Modified 01-06-06 by K. YESSAD:
!          - relaxation of thin layer hypothesis: new geometric array RCORIC
!        Modified 01-05-25 J. Masek: Cleaning, useless interface removed
!        R. El Khatib : 01-12-06 Cleaning sm variables
!        Modified 01-06-06 by K. YESSAD:
!          - relaxation of thin layer hypothesis: new geometric array RCORIC
!        Modified 01-11-09 by C. Moussy(jma) : EALFAL,EALFAM + modify NGPLAT for LMAP=F
!        Modified 02-10-23 by K. YESSAD: make possible the use of
!         NTCMAX=NDLON/2.
!        Modified 03-04-14 by A.Bogatchev NLOEN after G.R. b-level
!        Modified 03-12-03 by JM.AUDOIN incorrect merge for NGPLAT 
!        Modified 03-08-25 by F. Vana: Geographical correction for SLHD
!        R. El Khatib 04-07-22 Remove erroneous OMP directives
!        A. Bogatchev 06-10-18 Replace MYSETB wtih MY_REGION_EW
!        S. Ivatek-S. 07-04-10 Initialisation for NEC
!        01-Aug-2007 J. Masek  Fix for SLHD in vertical plane 2D model.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDLUNL   ,NDGLG    ,&
 & NDGENL  ,NDGUXL ,NDGUNL  ,NDLON    ,&
 & NDGUXG   ,NDGUNG  ,NDLUXG   , NDLUNG   ,NDLUXL, NTCMAX   ,&
 & NSMAX    ,NMSMAX   ,NDGLL  ,LNOEXTZ
USE YEMDIM   , ONLY : NGALEF
USE YOMGEM   , ONLY : RCOLON   ,RSILON   ,RINDX    ,RINDY    ,&
 & RATATH   ,RATATX   ,&
 & NLOEN    ,NLOENG   ,NMEN     ,NMENG    ,&
 & NSTAGP   ,NESTAGP  ,&
 & NGPTOT   ,NBEEGP   ,NBNEGP   ,NMENTC   ,&
 & NTSTAGP  
USE YEMGEO   , ONLY : LMAP     ,ELX      ,ELY
USE YEMBICU  , ONLY : EALFA,  EALFAL  ,EALFAM
USE YOMCT0   , ONLY :    LRPLANE  ,LOUTPUT   ,NPRINTLEV,&
 & LRETCFOU ,LWRTCFOU  ,LTENC  
USE YOMDYNA  , ONLY : LSLHD
USE YOMLUN   , ONLY : NULOUT
USE YOMLEG   , ONLY : RMU      ,RSQM2    ,RLATIG
USE YOMGC    , ONLY : RCORI    ,GEMU     ,GSQM2    ,GELAM    ,&
 & GELAT    ,GECLO    ,GESLO    ,GM       ,GOMVRL   ,&
 & GOMVRM   ,GNORDL   ,GNORDM   ,OROG     ,OROGL    ,&
 & OROGM    ,OROGLL   ,OROGMM   ,OROGLM   ,GAW, NGPLAT, &
 & NUNIQUEGP,RCORIC   ,GNORDLCL ,GNORDMCL ,GNORDMCM
USE YOMMP    , ONLY :    MY_REGION_EW   ,NPTRLS   ,NSTA     ,&
 & NONL     ,MYLATS   ,NPTRFLOFF,&
 & MYSETW  ,MYPROC 
USE YOMSLD   , ONLY : SLHDP

!     ------------------------------------------------------------------

IMPLICIT NONE

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IENDL, IENDLAT, IENDLON, IEROF, IGLG, IGLGLO,&
 & IROF, IROFT,  ISTAL, ISTALAT, ISTLAT, &
 & ISTLON, JGL, JGLGLO, JLON ,IDLON 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!*       2.   Initialize NLOEN, NMEN, NMENTC.
!             -------------------------------

IF (LHOOK) CALL DR_HOOK('SUEGEO2',0,ZHOOK_HANDLE)
ISTAL=1
IENDL=NDGLL

! * Compute NMEN and NLOEN:
DO JGL=ISTAL,IENDL
  IGLGLO = NPTRLS(MYSETW)+JGL-1
  NLOEN(JGL)=NLOENG(IGLGLO)
  NMEN (JGL)=NMENG(IGLGLO)
ENDDO

! * Compute NMENTC:
IF (LRETCFOU.OR.LWRTCFOU) THEN

  ! * Case NTCMAX=NDLON/2:
  IF (NTCMAX == NDLON/2) NMENTC(1:NDGLG)=NLOENG(1:NDGLG)/2

  ! * Other cases: one always assumes that:
  !   - NTCMAX <= NMSMAX in plane geometry.
  IF (.NOT.(NTCMAX == NDLON/2)) THEN
    DO JGLGLO=1,NDGLG
      NMENTC(JGLGLO)=MIN(NMENG(JGLGLO),NTCMAX)
    ENDDO
  ENDIF 
ENDIF

! * Print NLOEN, NMEN, NMENTC.
IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN

  WRITE(UNIT=NULOUT,FMT='(''(JGL,NLOEN,NMEN) '')')
  WRITE(UNIT=NULOUT,FMT='(8(1X,''('',I4,I4,I4,'')''))')&
   & (JGL,NLOEN(JGL),NMEN(JGL),JGL=ISTAL,IENDL)  
  IF (LRETCFOU.OR.LWRTCFOU) THEN
    WRITE(UNIT=NULOUT,FMT='('' (-- print DM-global array NMENTC --) '')')
    WRITE(UNIT=NULOUT,FMT='('' (JGLGLO,NMENTC) '')')
    WRITE(UNIT=NULOUT,FMT='(8(1X,''('',I4,I4,'')''))')&
     & (JGLGLO,NMENTC(JGLGLO),JGLGLO=1,NDGLG)  
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*     3.   ALLOCATE AND COMPUTE START POSITION OF LATITUDES IN GRID POINT
!             ARRAYS LIKE RATATH
!             --------------------------------------------------------------

IF(LNOEXTZ) THEN
  ISTALAT=NDGUNL
  IENDLAT=NDGUXL
ELSE
  ISTALAT=1
  IENDLAT=NDGENL
ENDIF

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
IF(LNOEXTZ) THEN
  IDLON=NDLUXG-NDLUNG+1
ELSE
  IDLON=NDLON
ENDIF

DO JGL=ISTALAT,IENDLAT
  IGLG=MYLATS(JGL)
  IF (NONL(NPTRFLOFF+JGL,MY_REGION_EW) > 0) THEN
    NSTAGP(JGL)=IROF
    IF (IGLG <= NDGUXG) THEN
      IROF=IROF+NDLUXL(NPTRFLOFF+JGL,MY_REGION_EW)-&
            &NDLUNL(NPTRFLOFF+JGL,MY_REGION_EW)+1
    ELSE
      IROF=IROF+NONL(NPTRFLOFF+JGL,MY_REGION_EW)
      NBNEGP=NBNEGP+NONL(NPTRFLOFF+JGL,MY_REGION_EW)
    ENDIF
  ELSE
    NSTAGP(JGL)=0
  ENDIF
ENDDO
DO JGL=ISTALAT,IENDLAT
  IGLG=MYLATS(JGL)
  IF (NONL(NPTRFLOFF+JGL,MY_REGION_EW) > 0) THEN
    IF (IGLG <= NDGUXG) THEN
      NESTAGP(JGL)=IROF+IEROF-1
      IEROF=IEROF+IDLON-NDLUXG
      NBEEGP=NBEEGP+IDLON-NDLUXG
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
  IF (NONL(NPTRFLOFF+JGL,MY_REGION_EW) > 0) THEN
    NTSTAGP(JGL)=IROFT
    IROFT=IROFT+NONL(NPTRFLOFF+JGL,MY_REGION_EW)
  ELSE
    NTSTAGP(JGL)=0
  ENDIF
ENDDO

IF (LOUTPUT) THEN
  WRITE(UNIT=NULOUT,FMT='('' NSTAGP'')')
  WRITE(UNIT=NULOUT,FMT='(24(1X,I6))')(NSTAGP(JGL),JGL=ISTALAT,IENDLAT)
  WRITE(UNIT=NULOUT,FMT='('' NESTAGP'')')
  WRITE(UNIT=NULOUT,FMT='(24(1X,I6))')(NESTAGP(JGL),JGL=ISTALAT,IENDLAT)
ENDIF

!     ------------------------------------------------------------------

!*       4.   Initialize part of YOMGC and YEMGEO for Arpege-Aladin
!             -----------------------------------------------------

!*       4.1.    ALLOCATE ARRAYS
!                ---------------

ALLOCATE(RCORI  (NGPTOT))
WRITE(NULOUT,9990) 'RCORI    ',SIZE(RCORI    ),SHAPE(RCORI    )
ALLOCATE(RCORIC (NGPTOT))
WRITE(NULOUT,9990) 'RCORIC   ',SIZE(RCORIC   ),SHAPE(RCORIC   )
ALLOCATE(GEMU   (NGPTOT))
WRITE(NULOUT,9990) 'GEMU     ',SIZE(GEMU     ),SHAPE(GEMU     )
ALLOCATE(GSQM2  (NGPTOT))
WRITE(NULOUT,9990) 'GSQM2    ',SIZE(GSQM2    ),SHAPE(GSQM2    )
ALLOCATE(GELAM  (NGPTOT))
WRITE(NULOUT,9990) 'GELAM    ',SIZE(GELAM    ),SHAPE(GELAM    )
ALLOCATE(GELAT  (NGPTOT))
WRITE(NULOUT,9990) 'GELAT    ',SIZE(GELAT    ),SHAPE(GELAT    )
ALLOCATE(GECLO  (NGPTOT))
WRITE(NULOUT,9990) 'GECLO    ',SIZE(GECLO    ),SHAPE(GECLO    )
ALLOCATE(GESLO  (NGPTOT))
WRITE(NULOUT,9990) 'GESLO    ',SIZE(GESLO    ),SHAPE(GESLO    )
ALLOCATE(GM     (NGPTOT))
WRITE(NULOUT,9990) 'GM       ',SIZE(GM       ),SHAPE(GM       )
ALLOCATE(NUNIQUEGP(NGPTOT))
WRITE(NULOUT,9990) 'NUNIQUEGP  ',SIZE(NUNIQUEGP  ),SHAPE(NUNIQUEGP  )
ALLOCATE(GOMVRL (NGPTOT))
WRITE(NULOUT,9990) 'GOMVRL   ',SIZE(GOMVRL   ),SHAPE(GOMVRL   )
ALLOCATE(GOMVRM (NGPTOT))
WRITE(NULOUT,9990) 'GOMVRM   ',SIZE(GOMVRM   ),SHAPE(GOMVRM   )
ALLOCATE(GNORDL (NGPTOT))
WRITE(NULOUT,9990) 'GNORDL   ',SIZE(GNORDL   ),SHAPE(GNORDL   )
ALLOCATE(GNORDM (NGPTOT))
WRITE(NULOUT,9990) 'GNORDM   ',SIZE(GNORDM   ),SHAPE(GNORDM   )
ALLOCATE(GAW (NGPTOT))
WRITE(NULOUT,9990) 'GAW   ',SIZE(GAW   ),SHAPE(GAW   )
ALLOCATE(NGPLAT (NGPTOT))
WRITE(NULOUT,9990) 'NGPLAT   ',SIZE(NGPLAT   ),SHAPE(NGPLAT   )
ALLOCATE(GNORDLCL (NGPTOT))
WRITE(NULOUT,9990) 'GNORDLCL ',SIZE(GNORDLCL ),SHAPE(GNORDLCL )
ALLOCATE(GNORDMCL (NGPTOT))
WRITE(NULOUT,9990) 'GNORDMCL ',SIZE(GNORDMCL ),SHAPE(GNORDMCL )
ALLOCATE(GNORDMCM (NGPTOT))
WRITE(NULOUT,9990) 'GNORDMCM ',SIZE(GNORDMCM ),SHAPE(GNORDMCM )

!*        ALLOCATE SPACE FOR AND INITIALIZE CURVATURE TERMS RATATH, RATATX
!         ----------------------------------------------------------------

ALLOCATE(RATATH (NGPTOT))
WRITE(NULOUT,9990) 'RATATH   ',SIZE(RATATH   ),SHAPE(RATATH   )
ALLOCATE(RATATX (NGPTOT))
WRITE(NULOUT,9990) 'RATATX   ',SIZE(RATATX   ),SHAPE(RATATX   )
ALLOCATE(RSQM2 (NGPTOT))
WRITE(NULOUT,9990) 'RSQM2    ',SIZE(RSQM2    ),SHAPE(RSQM2    )
ALLOCATE(RCOLON (NGPTOT))
WRITE(NULOUT,9990) 'RCOLON   ',SIZE(RCOLON   ),SHAPE(RCOLON   )
ALLOCATE(RSILON (NGPTOT))
WRITE(NULOUT,9990) 'RSILON   ',SIZE(RSILON   ),SHAPE(RSILON   )

ALLOCATE(RINDX  (NGPTOT))
WRITE(NULOUT,9990) 'RINDX    ',SIZE(RINDX    ),SHAPE(RINDX    )
ALLOCATE(RINDY  (NGPTOT))
WRITE(NULOUT,9990) 'RINDY    ',SIZE(RINDY    ),SHAPE(RINDY    )

ALLOCATE(OROG   (NGPTOT))
WRITE(NULOUT,9990) 'OROG     ',SIZE(OROG     ),SHAPE(OROG     )
ALLOCATE(OROGL  (NGPTOT))
WRITE(NULOUT,9990) 'OROGL    ',SIZE(OROGL    ),SHAPE(OROGL    )
ALLOCATE(OROGM  (NGPTOT))
WRITE(NULOUT,9990) 'OROGM    ',SIZE(OROGM    ),SHAPE(OROGM    )
ALLOCATE(OROGLL (NGPTOT))
WRITE(NULOUT,9990) 'OROGLL   ',SIZE(OROGLL   ),SHAPE(OROGLL   )
ALLOCATE(OROGMM (NGPTOT))
WRITE(NULOUT,9990) 'OROGMM   ',SIZE(OROGMM   ),SHAPE(OROGMM   )
ALLOCATE(OROGLM (NGPTOT))
WRITE(NULOUT,9990) 'OROGLM   ',SIZE(OROGLM   ),SHAPE(OROGLM   )
ALLOCATE(EALFA(NGPTOT+1,NGALEF))
WRITE(NULOUT,9990) 'EALFA    ',SIZE(EALFA    ),SHAPE(EALFA    )
ALLOCATE(EALFAL(NGPTOT,NGALEF))
WRITE(NULOUT,9990) 'EALFAL    ',SIZE(EALFAL    ),SHAPE(EALFAL    )
ALLOCATE(EALFAM(NGPTOT,NGALEF))
WRITE(NULOUT,9990) 'EALFAM    ',SIZE(EALFAM    ),SHAPE(EALFAM    )

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!*       4.2.    CALCULATIONS 
!                ------------

IF(LNOEXTZ) THEN
  ISTLAT=NDGUNL
  IENDLAT=NDGUXL
ELSE
  ISTLAT=1
  IENDLAT=NDGENL
ENDIF

IF (LMAP) THEN

  ! Here CALL EGGX used to be before
  ! Now we only make the interface to DM-local fields here

  IROF=1
  DO JGL =ISTLAT,IENDLAT
    IGLG=MYLATS(JGL)
    ISTLON=NSTA(NPTRFLOFF+JGL,MY_REGION_EW)
    IENDLON=NSTA(NPTRFLOFF+JGL,MY_REGION_EW)+NONL(NPTRFLOFF+JGL,MY_REGION_EW)-1

    DO JLON=ISTLON,IENDLON
      NGPLAT(IROF)=IGLG
      NUNIQUEGP(IROF)=IDLON*(IGLG-1)+JLON
      IROF=IROF+1
    ENDDO
  ENDDO

ELSE

!$OMP PARALLEL DO PRIVATE(IROF)
  DO IROF=1,NGPTOT
    NUNIQUEGP(IROF)=0
    NGPLAT(IROF)=0
  ENDDO
!$OMP END PARALLEL DO
!-    tendency coupling 
  IF (LTENC) THEN
    IROF=1
    DO JGL =ISTLAT,IENDLAT
      IGLG=MYLATS(JGL)
      ISTLON=NSTA(NPTRFLOFF+JGL,MY_REGION_EW)
      IENDLON=NSTA(NPTRFLOFF+JGL,MY_REGION_EW)+NONL(NPTRFLOFF+JGL,MY_REGION_EW)-1

      DO JLON=ISTLON,IENDLON
        NGPLAT(IROF)=IGLG
        IROF=IROF+1
      ENDDO
    ENDDO
  ENDIF

ENDIF

IF (LRPLANE) THEN
  IROF=1
  DO JGL =ISTLAT,IENDLAT
    IGLG=MYLATS(JGL)
    ISTLON=NSTA(NPTRFLOFF+JGL,MY_REGION_EW)
    IENDLON=NSTA(NPTRFLOFF+JGL,MY_REGION_EW)+NONL(NPTRFLOFF+JGL,MY_REGION_EW)-1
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

RLATIG(:)=0.0_JPRB
RMU(:)=0.0_JPRB

IF (LOUTPUT) THEN
  WRITE(NULOUT,'('' FAILE - SAFE VARIABLES IN ALADIN: '')')
  WRITE(NULOUT,'('' RLATIG= '',E14.7,'' RMU= '',E14.7)')RLATIG(1), RMU(1)
ENDIF

!     ------------------------------------------------------------------

!*      6.   Resolution correction for SLHD
!            ------------------------------

IF (LSLHD) THEN
  IF ( (NMSMAX == 0) .AND. (NSMAX > 0) ) THEN
    SLHDP=ELY/REAL(NSMAX)
  ELSEIF ( (NMSMAX > 0) .AND. (NSMAX == 0) ) THEN
    SLHDP=ELX/REAL(NMSMAX)
  ELSEIF ( (NMSMAX > 0) .AND. (NSMAX > 0) ) THEN
    SLHDP=SQRT( ELX*ELX/(REAL(NMSMAX)*REAL(NMSMAX)) + &
     & ELY*ELY/(REAL(NSMAX)*REAL(NSMAX)) )
  ELSE
    CALL ABOR1(' SUEGEO2: SLHD setup works just for NSMAX>0 .or. NMSMAX>0')
  ENDIF
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEGEO2',1,ZHOOK_HANDLE)
END SUBROUTINE SUEGEO2
