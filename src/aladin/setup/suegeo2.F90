SUBROUTINE SUEGEO2

!**** *SUEGEO2*  - Initialize geometry parameters in LAM models: part 1b
 
!     Purpose. 
!     -------- 
!        Initialize geometry and biperiodicisation keys: part 1b
!        LAM version of SUGEM1B.

!        Initialize some quantities of YOMGEM:
!         * part 1: NLOEN,NMEN,NMENTC
!         * part 2: NSTAGP,NTSTAGP

!**   Interface.
!     ----------
!        *CALL* *SUEGEO2

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!      Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*
!      Original : 92-02-24

!     Modifications.
!     --------------
!      Modified 01-03-14 M. Szczech: Phasing ->AL15 ( + no more lmessp)
!      Modified 01-03-23 M. Janousek: Move of CALL EGGX to SUEGEO1
!      Modified 01-06-06 by K. YESSAD: new geometric array RCORIC
!      Modified 01-05-25 J. Masek: Cleaning, useless interface removed
!      R. El Khatib : 01-12-06 Cleaning sm variables
!      Modified 01-11-09 by C. Moussy(jma) : EALFAL,EALFAM + modify NGPLAT for LMAP=F
!      Modified 02-03-22 M. Jerczynski: removal of LRETC and LWRTC
!      Modified 02-10-23 by K. YESSAD: make possible the use of NTCMAX=NDLON/2.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified 03-04-14 by A.Bogatchev NLOEN after G.R. b-level
!      Modified 03-12-03 by JM.AUDOIN incorrect merge for NGPLAT 
!      Modified 03-08-25 by F. Vana: Geographical correction for SLHD
!      R. El Khatib 04-07-22 Remove erroneous OMP directives
!      A. Bogatchev 06-10-18 Replace MYSETB wtih MY_REGION_EW
!      S. Ivatek-S. 07-04-10 Initialisation for NEC
!      01-Aug-2007 J. Masek  Fix for SLHD in vertical plane 2D model.
!      K. Yessad (Jan 2010): remove useless variables.
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!      K. Yessad (Jul 2011): SLHDP, GSGEOM and CSGEOM now in SUEBIG.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDLUNL   ,NDLUXL   ,NDGLG    ,&
 & NDGENL   ,NDLON    ,NDGUXG   ,NTCMAX   ,NDGLL  
USE YOMGEM   , ONLY : NLOEN    ,NLOENG   ,NMEN     ,NMENG    ,NSTAGP   ,&
 & NMENTC   ,NTSTAGP  
USE YOMCT0   , ONLY : LOUTPUT   ,NPRINTLEV,LRETCFOU ,LWRTCFOU
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : MY_REGION_EW   ,NPTRLS   ,NSTA     ,&
 & NONL     ,MYLATS   ,NPTRFLOFF,MYSETW  

!     ------------------------------------------------------------------

IMPLICIT NONE

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IENDL, IENDLAT, IGLG, IGLGLO,&
 & IROF, IROFT,  ISTAL, ISTALAT, JGL, JGLGLO

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------


!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEGEO2',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.   Initialize NLOEN, NMEN, NMENTC.
!             -------------------------------

! ky: .NOT.LELAM counterpart of these calculations is in part 2 of SUGEM1B.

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

!*     2.   ALLOCATE AND COMPUTE START POSITION OF LATITUDES IN GRID POINT
!           --------------------------------------------------------------

! ky: .NOT.LELAM counterpart of these calculations is in part 3 of SUGEM1B.
!     NTSTAGP is ignored (useless) in global models.

IF(LNOEXTZ) THEN
  ISTALAT=NDGUNL
  IENDLAT=NDGUXL
ELSE
  ISTALAT=1
  IENDLAT=NDGENL
ENDIF

ALLOCATE(NSTAGP(ISTALAT:IENDLAT))
WRITE(NULOUT,9990) 'NSTAGP   ',SIZE(NSTAGP ),SHAPE(NSTAGP )
ALLOCATE(NTSTAGP(ISTALAT:IENDLAT))
WRITE(NULOUT,9990) 'NTSTAGP   ',SIZE(NTSTAGP ),SHAPE(NTSTAGP )

! * Compute NSTAGP:
IROF=1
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
      IROF=IROF+NDLUXL(NPTRFLOFF+JGL,MY_REGION_EW)-NDLUNL(NPTRFLOFF+JGL,MY_REGION_EW)+1
    ELSE
      IROF=IROF+NONL(NPTRFLOFF+JGL,MY_REGION_EW)
    ENDIF
  ELSE
    NSTAGP(JGL)=0
  ENDIF
ENDDO

! * Compute NTSTAGP:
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
ENDIF

!     ------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEGEO2',1,ZHOOK_HANDLE)
END SUBROUTINE SUEGEO2
