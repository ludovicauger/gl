SUBROUTINE SUEGEM1B

!**** *SUEGEM1B*  - Initialize geometry parameters in LAM models: part 1b

!     Purpose.
!     --------
!        Initialize geometry and biperiodicisation keys: part 1b
!        LAM version of SUGEM1B.

!        Initialize some quantities of YOMGEM:
!         * part 1: R4JP,RC2P1,RC2M1,RCOR0,RCOR1
!         * part 2: NLOEN,NMEN,NMENTC
!         * part 3: NSTAGP,NTSTAGP
!         * Part 4: TEQK,TEQC,TEQK.

!**   Interface.
!     ----------
!        *CALL* *SUEGEM1B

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
!        None

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!      Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*
!      Original : 92-02-24
!      Initial name: SUEGEO2

!     Modifications.
!     --------------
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
!      K. Yessad (Dec 2011): renaming into SUEGEM1B; make it the mirror of SUGEM1B.
!      B. Bochenek 15-04-2013 - Phasing cy40, coherence with modified modules
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMCST   , ONLY : RPI
USE YOMDIM   , ONLY : NDLUNL   ,NDLUXL   ,NDGLG    ,&
 & NDGENL   ,NDLON    ,NDGUXG   ,NTCMAX   ,NDGLL
USE YEMDIM   , ONLY : NNOEXTZX ,NNOEXTZY
USE YOMGEM   , ONLY : NLOEN    ,NLOENG   ,&
 & NMEN     ,NMENTC   ,NMENG    ,NSTAGP   ,NTSTAGP  ,&
 & R4JP     ,RC2P1    ,RC2M1    ,RCOR0    ,RCOR1    ,&
 & REFLCAPE ,REFLKUO  ,REFLRHC  ,TEQC     ,TEQK     ,TEQH
USE YOMCT0   , ONLY : NPRINTLEV,LOUTPUT  ,LRETCFOU ,LWRTCFOU
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : MY_REGION_EW,NPTRLS   ,NONL     ,NPTRFLOFF,MYLATS
USE YOMMP0   , ONLY : MYSETW
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IENDL, IENDLAT, IGLG, IGLGLO,&
 & IROF, IROFT,  ISTAL, ISTALAT, JGL, JGLGLO

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEGEM1B',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.     Initialize constants
!                --------------------

! k.y.: .NOT.LELAM counterpart of this piece of code is in part 1 of SUGEM1B

R4JP   = REAL(NDGLG-NNOEXTZY,JPRB)/RPI ! should not be used in LAM models
RC2P1  = 2.0_JPRB             ! should not be used in LAM models
RC2M1  = 0.0_JPRB             ! should not be used in LAM models
RCOR0  = 0.0_JPRB
RCOR1  = 0.0_JPRB
IF (LOUTPUT) THEN
  WRITE(NULOUT,'('' FAILE - SAFE VARIABLES IN ALADIN: '')')
  WRITE(NULOUT,'('' R4JP  = '',E14.7,'' RC2P1 = '',E14.7,&
   & '' RC2M1  = '',E14.7)') R4JP, RC2P1, RC2M1
  WRITE(NULOUT,'('' RCOR0 = '',E14.7,'' RCOR1 = '',E14.7)') RCOR0,RCOR1
ENDIF

!     ------------------------------------------------------------------

!*       2.    Initialize NLOEN, NMEN, NMENTC.
!              -------------------------------

! ky: .NOT.LELAM counterpart of these calculations is in part 2 of SUGEM1B.

ISTAL=1
IENDL=NDGLL

! * Compute NMEN and NLOEN:
DO JGL=ISTAL,IENDL
  IGLGLO = NPTRLS(MYSETW)+JGL-1
  NMEN(JGL)=NMENG(IGLGLO)
  NLOEN(JGL)=NLOENG(IGLGLO)
ENDDO

! * Compute NMENTC:
IF (LRETCFOU.OR.LWRTCFOU) THEN

  ! * Case NTCMAX=NDLON/2:
  IF (NTCMAX == NDLON/2) NMENTC(1:NDGLG-NNOEXTZY)=NLOENG(1:NDGLG-NNOEXTZY)/2

  ! * Other cases: one always assumes that:
  !   - NTCMAX <= NMSMAX in plane geometry.
  IF (.NOT.(NTCMAX == NDLON/2)) THEN
    DO JGLGLO=1,NDGLG-NNOEXTZY
      NMENTC(JGLGLO)=MIN(NMENG(JGLGLO),NTCMAX)
    ENDDO
  ENDIF

ENDIF

! * Print NLOEN, NMEN, NMENTC.
IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN

  WRITE(UNIT=NULOUT,FMT='('' (JGL,NLOEN,NMEN) '')')
  WRITE(UNIT=NULOUT,FMT='(8(1X,''('',I4,I4,I4,'')''))')&
   & (JGL,NLOEN(JGL),NMEN(JGL),JGL=ISTAL,IENDL)  
  IF (LRETCFOU.OR.LWRTCFOU) THEN
    WRITE(UNIT=NULOUT,FMT='('' (-- print DM-global array NMENTC --) '')')
    WRITE(UNIT=NULOUT,FMT='('' (JGLGLO,NMENTC) '')')
    WRITE(UNIT=NULOUT,FMT='(8(1X,''('',I4,I4,'')''))')&
     & (JGLGLO,NMENTC(JGLGLO),JGLGLO=1,NDGLG-NNOEXTZY)  
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       3.     Compute NSTAGP and NTSTAGP
!               --------------------------

! ky: .NOT.LELAM counterpart of these calculations is in part 3 of SUGEM1B.
!     NTSTAGP is ignored (useless) in global models.

ISTALAT=1
IENDLAT=NDGENL

ALLOCATE(NSTAGP(ISTALAT:IENDLAT))
WRITE(NULOUT,9990) 'NSTAGP   ',SIZE(NSTAGP ),SHAPE(NSTAGP )
ALLOCATE(NTSTAGP(ISTALAT:IENDLAT))
WRITE(NULOUT,9990) 'NTSTAGP   ',SIZE(NTSTAGP ),SHAPE(NTSTAGP )

! * Compute NSTAGP:
IROF=1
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

IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(UNIT=NULOUT,FMT='('' NSTAGP'')')
  WRITE(UNIT=NULOUT,FMT='(24(1X,I6))')(NSTAGP(JGL),JGL=ISTALAT,IENDLAT)
  WRITE(UNIT=NULOUT,FMT='('' NTSTAGP'')')
  WRITE(UNIT=NULOUT,FMT='(24(1X,I6))')(NTSTAGP(JGL),JGL=ISTALAT,IENDLAT)
ENDIF

!     ------------------------------------------------------------------

!*       4.     Compute TEQK,TEQC,TEQH
!               ----------------------

! ky: the .NOT.LELAM counterpart of these calculations is in part 4 of SUGEM1B.
!     In case of modification consistency must be checked between SUEGEM1B and SUGEM1B.

!     Constant TEQC, TEQK, TEQH used as a threshold in the physics for inhibating convection.
TEQK = REFLKUO / MIN(EDELX, EDELY)
TEQC = REFLCAPE / MIN(EDELX, EDELY)
TEQH = REFLRHC / MIN(EDELX, EDELY)

WRITE(UNIT=NULOUT,FMT='(6(A,E16.7))')&
 & ' REFLKUO= ',REFLKUO,' TEQK= ',TEQK,&
 & ' REFLCAPE= ',REFLCAPE,' TEQC= ',TEQC,&
 & ' REFLRHC= ',REFLRHC,' TEQH= ',TEQH

!     ------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEGEM1B',1,ZHOOK_HANDLE)
END SUBROUTINE SUEGEM1B
