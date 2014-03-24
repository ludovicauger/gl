SUBROUTINE SUGEM_NAML

!**** *SUGEM_NAML*  - Initialize geometry parameters: namelist variables

!     Purpose.
!     --------
!           Initialize geometry: namelist variables

!**   Interface.
!     ----------
!        *CALL* *SUGEM_NAML

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        See #include below

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!                   SURGRI -  read NLOENG on namelist
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib 05-02-25 Bugfix after the dimension of NUMEN
!      F. Bouyssel 05-03-01 REFLRHC
!      K. Yessad (Sept 2008): Gaussian lat and weights => dummy arg
!      K. Yessad (Sept 2008): Prune conf 951.
!      K. Yessad (Nov 2008): rename arp/SUGAW into arp/SUGAWA.
!      K. Yessad (Aug 2009): prune conf 912, externalise conf 911.
!      K. Yessad (May 2012): split; first part in SUGEM_NAML.
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMARG   , ONLY : NULOEN, NARGS, NUHTYP, NUSTTYP, USTRET, UMUCEN, ULOCEN  
USE YOMDIM   , ONLY : YRDIM
USE YOMGEM   , ONLY : YRGEM
USE YOMCT0   , ONLY : LFPART2, NPRINTLEV, LECMWF, LELAM, LALLOPR
USE YOMMP0   , ONLY : LOUTPUT
USE YOMLUN   , ONLY : NULOUT, NULNAM, NULERR
USE YOEPHY   , ONLY : LEPHYS
USE YOMFPG   , ONLY : FPNLGINC

!     ------------------------------------------------------------------

IMPLICIT NONE

!     ------------------------------------------------------------------

REAL(KIND=JPRB), POINTER :: RMUCEN,RLOCEN,RSTRET,RNLGINC
INTEGER(KIND=JPIM), POINTER :: NSTTYP,NHTYP

#include "namgem.nam.h"

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZNLGINC
INTEGER(KIND=JPIM) ::  JGL, IDNLGINC
LOGICAL :: LLGRID, LLP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posnam.intfb.h"
#include "surgri.intfb.h"

!     ------------------------------------------------------------------

ASSOCIATE(NDGLG=>YRDIM%NDGLG, NSMAX=>YRDIM%NSMAX, NDGSUR=>YRDIM%NDGSUR, &
 & NCMAX=>YRDIM%NCMAX, NDGSAG=>YRDIM%NDGSAG, NDGENG=>YRDIM%NDGENG, &
 & NDLON=>YRDIM%NDLON)

RMUCEN  => YRGEM%RMUCEN
RLOCEN  => YRGEM%RLOCEN
RSTRET  => YRGEM%RSTRET
RNLGINC => YRGEM%RNLGINC
NSTTYP  => YRGEM%NSTTYP
NHTYP   => YRGEM%NHTYP 

IF (LHOOK) CALL DR_HOOK('SUGEM_NAML',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------
!*       1.    Initialize YOMGEM.
!              ------------------

!*    1.1   SET DEFAULT VALUES.

!        1.1.1 Set implicit default values

IF (NARGS /= 0.OR.LFPART2) THEN
  RMUCEN =UMUCEN
  RLOCEN =ULOCEN
  RSTRET =USTRET
  NSTTYP =NUSTTYP
  NHTYP  =NUHTYP
  ! We try to guess the value of RNLGINC : 0., 0.1, 0.2, ...,0.5, ... or 1. : 
  IF (ABS(RSTRET-1.0_JPRB)>100.0_JPRB*TINY(1.0_JPRB)) THEN
    ZNLGINC=REAL(NDLON-3-2*NSMAX,JPRB)/REAL(NSMAX,JPRB)
  ELSE
    ZNLGINC=REAL(NDLON-1-2*NSMAX,JPRB)/REAL(NSMAX,JPRB)
  ENDIF
  IDNLGINC=NINT(ZNLGINC*10._JPRB)
  RNLGINC=REAL(IDNLGINC,JPRB)/10._JPRB
ELSE
  RMUCEN =1._JPRB
  RLOCEN =0._JPRB
  RSTRET =1._JPRB
  NSTTYP =1
  NHTYP  =0
  RNLGINC=1._JPRB
ENDIF

!        1.1.2 Modify default values according to LECMWF

IF (LECMWF) THEN
  LLGRID=NSMAX > (NDLON+3)/3
  IF (LLGRID) THEN
    RNLGINC=0._JPRB
  ELSE
    RNLGINC=1._JPRB
  ENDIF
ENDIF

!*    1.2 MODIFY VALUES

!        1.2.1  READ NAMELIST.

CALL POSNAM(NULNAM,'NAMGEM')
READ(NULNAM,NAMGEM)

!        1.2.2  OVERWRITE NAMELIST WITH COMMAND LINE ARGUMENTS
IF (NARGS /= 0.OR.LFPART2) THEN
  IF (RSTRET /= USTRET) THEN
    RSTRET=USTRET
    WRITE(NULERR,*) 'RSTRET  OVERWRITTEN BY COMAND LINE'
  ENDIF
  IF (RMUCEN /= UMUCEN) THEN
    RMUCEN=UMUCEN
    WRITE(NULERR,*) 'RMUCEN  OVERWRITTEN BY COMAND LINE'
  ENDIF
  IF (RLOCEN /= ULOCEN) THEN
    RLOCEN=ULOCEN
    WRITE(NULERR,*) 'RLOCEN  OVERWRITTEN BY COMAND LINE'
  ENDIF
  IF (NHTYP /= NUHTYP) THEN
    NHTYP=NUHTYP
    WRITE(NULERR,*) 'NHTYP  OVERWRITTEN BY COMAND LINE'
  ENDIF
  IF (NSTTYP /= NUSTTYP) THEN
    NSTTYP=NUSTTYP
    WRITE(NULERR,*) 'NSTTYP  OVERWRITTEN BY COMAND LINE'
  ENDIF
ENDIF

!        1.2.3  RESET VARIABLES AND TEST

IF (LEPHYS.AND.NSTTYP /= 1) THEN
  WRITE(NULOUT,FMT='('' ERROR NSTTYP MUST BE 1 IF LEPHYS=.TRUE.'')')
  CALL ABOR1(' SUGEM_NAML ')
ENDIF

IF (NSTTYP == 1) THEN
  RMUCEN=1._JPRB
  RLOCEN=0._JPRB
ENDIF

IF (LFPART2) THEN
  RNLGINC=FPNLGINC
ENDIF
RNLGINC=MIN(1.0_JPRB,MAX(0.0_JPRB,RNLGINC))

! RSTRET < 1. not allowed
IF ((RSTRET-1.0_JPRB) < -1.E-14_JPRB) THEN
  CALL ABOR1( ' SUGEM_NAML: RSTRET < 1. NOT ALLOWED, CHANGE THE POLE !')  
ENDIF

! Checkings on NCMAX.
IF (ABS(RSTRET-1.0_JPRB) < 1.E-14_JPRB) THEN
  ! No stretching
  IF (NCMAX /= NSMAX) CALL ABOR1(' SUGEM_NAML: IF NO STRETCHING NCMAX=NSMAX !')
ELSE
  ! Stretching
  IF (NCMAX<NSMAX) CALL ABOR1(' SUGEM_NAML: CHECK NCMAX !')
ENDIF

!        1.2.4  PRINTINGS

WRITE(NULOUT,*) ' '
WRITE(NULOUT,*) ' --- Printings in SUGEM_NAML:'
WRITE(NULOUT,FMT='('' NSTTYP = '',I6,&
 & '' RMUCEN = '',E13.7,'' RLOCEN = '',E13.7,&
 & '' RSTRET = '',E13.7)')NSTTYP,RMUCEN,RLOCEN,RSTRET  
WRITE(NULOUT,FMT='('' NHTYP  = '',I6)') NHTYP
WRITE(NULOUT,FMT='('' RNLGINC  = '',E13.7)') RNLGINC

!     ------------------------------------------------------------------
!*       2.    Allocations (moved from SUALLO)
!              -------------------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR

ALLOCATE(YRGEM%NLOEN  (NDGSAG:NDGENG))
IF(LLP)WRITE(NULOUT,9) 'NLOEN    ',SIZE(YRGEM%NLOEN    ),SHAPE(YRGEM%NLOEN    )
ALLOCATE(YRGEM%NLOENG (NDGSAG:NDGENG))
IF(LLP)WRITE(NULOUT,9) 'NLOENG   ',SIZE(YRGEM%NLOENG   ),SHAPE(YRGEM%NLOENG   )

!     ------------------------------------------------------------------
!*       3.    Initialize NLOENG.
!              ------------------

IF (NHTYP == 0) THEN
  DO JGL = NDGSAG, NDGENG
    YRGEM%NLOENG(JGL)=NDLON
  ENDDO
ELSEIF (NHTYP == 2) THEN
  IF (NARGS /= 0.OR.LFPART2) THEN
    ! read from file frame (currently command line).
    DO JGL = 1, (NDGLG+1)/2
      YRGEM%NLOENG(JGL)=NULOEN(JGL)
    ENDDO
    DO JGL = (NDGLG+1)/2+1, NDGLG
      YRGEM%NLOENG(JGL)=NULOEN(NDGLG-JGL+1)
    ENDDO
    IF (NDGSAG <= 0) THEN
      YRGEM%NLOENG(0)=YRGEM%NLOENG(1)
      YRGEM%NLOENG(NDGLG+1)=YRGEM%NLOENG(NDGLG)
    ENDIF
  ELSE
    ! read from namelist.
    CALL SURGRI(NULNAM,NULOUT,NDGLG,NDGSAG,NDGENG,YRGEM%NLOENG)
  ENDIF

  ! extra-polar latitudes extension.
  IF (NDGSUR > 0) THEN
!DIR$ IVDEP
!OCL NOVREC
    DO JGL = 1, NDGSUR
      YRGEM%NLOENG(1-JGL)=YRGEM%NLOENG(JGL)
      YRGEM%NLOENG(NDGLG+JGL)=YRGEM%NLOENG(NDGLG+1-JGL)
    ENDDO
  ENDIF
ELSE
  WRITE(NULOUT,FMT='('' ERROR NHTYP '')')
  CALL ABOR1(' SUGEM_NAML ')
ENDIF

!*    Prints NLOENG

IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(NULOUT,FMT='('' (JGL,NLOENG) '')')
  WRITE(NULOUT,FMT='(8(1X,''('',I4,I5,'')''))')&
   & (JGL,YRGEM%NLOENG(JGL),JGL=NDGSAG,NDGENG)  
ENDIF

!     ------------------------------------------------------------------
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGEM_NAML',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUGEM_NAML
