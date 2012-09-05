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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE YOMARG   , ONLY : NULOEN   ,NARGS    ,NUHTYP   ,NUSTTYP  ,&
 & USTRET   ,UMUCEN   ,ULOCEN  
USE YOMDIM   , ONLY : NDGLG    ,NDGSUR   ,NDGSAG   ,&
 & NDGENG   ,NDLON    ,NSMAX    ,NCMAX    ,NTMAX  
USE YOMGEM   , ONLY : NLOENG   ,NSTTYP   ,NHTYP    ,&
 & REFLCAPE ,REFLKUO  ,REFLRHC  ,&
 & RMUCEN   ,RLOCEN   ,RSTRET   ,RNLGINC  
USE YOMCT0   , ONLY : LFPART2  ,NPRINTLEV,LOUTPUT ,LECMWF
USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
USE YOEPHY   , ONLY : LEPHYS
USE YOMFPG   , ONLY : FPNLGINC

!     ------------------------------------------------------------------

IMPLICIT NONE

!     ------------------------------------------------------------------

#include "namgem.h"

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZNLGINC
INTEGER(KIND=JPIM) ::  JGL, IDNLGINC
LOGICAL :: LLGRID

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posnam.intfb.h"
#include "surgri.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUGEM_NAML',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------
!*       1.    Initialize YOMGEM.
!              ------------------

!*    1.1   SET DEFAULT VALUES.

REFLKUO=17558._JPRB
REFLCAPE=89558._JPRB
REFLRHC=150000._JPRB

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

! Checkings on NTMAX and NCMAX.
IF (ABS(RSTRET-1.0_JPRB) < 1.E-14_JPRB) THEN
  ! No stretching
  IF (NTMAX /= NSMAX) CALL ABOR1(' SUGEM_NAML: IF NO STRETCHING NTMAX=NSMAX !')
  IF (NCMAX /= NSMAX) CALL ABOR1(' SUGEM_NAML: IF NO STRETCHING NCMAX=NSMAX !')
ELSE
  ! Stretching
  IF (NTMAX<NSMAX .OR. NTMAX>NSMAX+10) CALL ABOR1(' SUGEM_NAML: CHECK NTMAX !')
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
WRITE(NULOUT,FMT='('' REFLKUO  = '',E13.7)') REFLKUO
WRITE(NULOUT,FMT='('' REFLCAPE = '',E13.7)') REFLCAPE
WRITE(NULOUT,FMT='('' REFLRHC  = '',E13.7)') REFLRHC

!     ------------------------------------------------------------------
!*       2.    Initialize NLOENG.
!              ------------------

IF (NHTYP == 0) THEN
  DO JGL = NDGSAG, NDGENG
    NLOENG(JGL)=NDLON
  ENDDO
ELSEIF (NHTYP == 2) THEN
  IF (NARGS /= 0.OR.LFPART2) THEN
    ! read from file frame (currently command line).
    DO JGL = 1, (NDGLG+1)/2
      NLOENG(JGL)=NULOEN(JGL)
    ENDDO
    DO JGL = (NDGLG+1)/2+1, NDGLG
      NLOENG(JGL)=NULOEN(NDGLG-JGL+1)
    ENDDO
    IF (NDGSAG <= 0) THEN
      NLOENG(0)=NLOENG(1)
      NLOENG(NDGLG+1)=NLOENG(NDGLG)
    ENDIF
  ELSE
    ! read from namelist.
    CALL SURGRI(NULNAM,NULOUT,NDGLG,NDGSAG,NDGENG,NLOENG)
  ENDIF

  ! extra-polar latitudes extension.
  IF (NDGSUR > 0) THEN
!DIR$ IVDEP
!OCL NOVREC
    DO JGL = 1, NDGSUR
      NLOENG(1-JGL)=NLOENG(JGL)
      NLOENG(NDGLG+JGL)=NLOENG(NDGLG+1-JGL)
    ENDDO
  ENDIF
ELSE
  WRITE(NULOUT,FMT='('' ERROR NHTYP '')')
  CALL ABOR1(' SUGEM_NAML ')
ENDIF

!*    3.6   Prints NLOENG

IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(NULOUT,FMT='('' (JGL,NLOENG) '')')
  WRITE(NULOUT,FMT='(8(1X,''('',I4,I5,'')''))')&
   & (JGL,NLOENG(JGL),JGL=NDGSAG,NDGENG)  
ENDIF

!!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGEM_NAML',1,ZHOOK_HANDLE)
END SUBROUTINE SUGEM_NAML
