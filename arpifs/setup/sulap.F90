SUBROUTINE SULAP(YDDIM)

!**** *SULAP * - Routine to initialize the Laplace space working common

!     Purpose.
!     --------
!           Initialize COMMON YOMLAP , initialize pointer arrays.

!**   Interface.
!     ----------
!        *CALL* *SULAP *

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        COMMON YOMLAP, corresponding arrays of the area 1 of the memory manager

!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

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
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      R. El Khatib : 04-08-05 use YEMDIM instead of calling ellips
!      K. Yessad 15-May-2006: memory optimisations for stretched geometry
!      0. Spaniel 15-Nov-2007: cleaning
!      R. El Khatib 27-Sep-2013 Cleaning for LAM
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIM   , ONLY : TDIM
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LALLOPR, LELAM
USE YOMCST   , ONLY : RA
USE YOMLAP   , ONLY : YRLAP
USE YOMMP0   , ONLY : NPRINTLEV, LOUTPUT, NPRTRW, MYSETW
USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIM) , INTENT(INOUT) :: YDDIM
INTEGER(KIND=JPIM), PARAMETER :: JPKS=KIND(YRLAP%RLAPDI)
INTEGER(KIND=JPIM), PARAMETER :: JPKD=KIND(1.0_JPRB)

INTEGER(KIND=JPIM) :: IC,  IM, INSM, IU,  JM, JMLOC, JN, JJ  

LOGICAL :: LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "trans_inq.h"
#include "ini_spec_dist.h"

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SULAP',0,ZHOOK_HANDLE)
ASSOCIATE(NCMAX=>YDDIM%NCMAX, NRESOL=>YDDIM%NRESOL, NSMAX=>YDDIM%NSMAX, &
 & NSPEC=>YDDIM%NSPEC, NSPEC2=>YDDIM%NSPEC2, NUMCP=>YDDIM%NUMCP, &
 & NUMP=>YDDIM%NUMP)

!     ------------------------------------------------------------------

!*       1.    Initialize Laplace space positioning.
!              -------------------------------------

IU = NULOUT
LLP = NPRINTLEV >= 1.OR. LALLOPR

ALLOCATE(YRLAP%MYMS(NUMCP))
IF(LLP)WRITE(IU,9) 'YRLAP%MYMS     ',SIZE(YRLAP%MYMS     ),SHAPE(YRLAP%MYMS     )
ALLOCATE(YRLAP%RLAPDI(-1:NSMAX+2))
IF(LLP)WRITE(IU,9) 'YRLAP%RLAPDI   ',SIZE(YRLAP%RLAPDI   ),SHAPE(YRLAP%RLAPDI   )
ALLOCATE(YRLAP%RLAPIN(-1:NSMAX+2))
IF(LLP)WRITE(IU,9) 'YRLAP%RLAPIN   ',SIZE(YRLAP%RLAPIN   ),SHAPE(YRLAP%RLAPIN   )
ALLOCATE(YRLAP%NASN0 (0:NSMAX))
IF(LLP)WRITE(IU,9) 'YRLAP%NASN0    ',SIZE(YRLAP%NASN0    ),SHAPE(YRLAP%NASN0    )
ALLOCATE(YRLAP%NASM0 (0:NSMAX))
IF(LLP)WRITE(IU,9) 'YRLAP%NASM0    ',SIZE(YRLAP%NASM0    ),SHAPE(YRLAP%NASM0    )
ALLOCATE(YRLAP%NASM0G(0:NSMAX))
IF(LLP)WRITE(IU,9) 'YRLAP%NASM0G   ',SIZE(YRLAP%NASM0G   ),SHAPE(YRLAP%NASM0G   )
ALLOCATE(YRLAP%NSPZERO(0:NSMAX))
IF(LLP)WRITE(IU,9) 'YRLAP%NSPZERO  ',SIZE(YRLAP%NSPZERO  ),SHAPE(YRLAP%NSPZERO  )
ALLOCATE(YRLAP%NVALUE (NSPEC2))
IF(LLP)WRITE(IU,9) 'YRLAP%NVALUE   ',SIZE(YRLAP%NVALUE   ),SHAPE(YRLAP%NVALUE   )

IF (LELAM) THEN
  ! nasm0 is not used in LAM models
ELSE
  CALL TRANS_INQ(KRESOL=NRESOL,KASM0=YRLAP%NASM0)
ENDIF
IF(LELAM .OR. NCMAX==NSMAX) THEN
  CALL TRANS_INQ(KRESOL=NRESOL,KMYMS=YRLAP%MYMS)
ELSE
  CALL INI_SPEC_DIST(NCMAX,NCMAX,NPRTRW,MYSETW,KMYMS=YRLAP%MYMS)
ENDIF


DO JN=0,NSMAX
  YRLAP%NASN0(JN)=JN*JN+JN+1
ENDDO

IF (.NOT.LELAM) THEN
  ALLOCATE(YRLAP%NSE0L(NUMP))
  IF(LLP)WRITE(IU,9) 'YRLAP%NSE0L    ',SIZE(YRLAP%NSE0L    ),SHAPE(YRLAP%NSE0L    )
  IC=0
  DO JMLOC=1,NUMP
    IM=YRLAP%MYMS(JMLOC)
    YRLAP%NSE0L(JMLOC)=IC
    IC=IC+(NSMAX+1-IM)
  ENDDO
  IF (IC /= NSPEC) CALL ABOR1('SULAP: IC /= NSPEC')
ENDIF


IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(NULOUT,'('' YRLAP%MYMS '')')
  WRITE(NULOUT,'(30(1X,I3))')(YRLAP%MYMS(JJ),JJ=1,NUMP)
  IF (.NOT.LELAM) THEN
    WRITE(NULOUT,'('' NASM0 '')')
    WRITE(NULOUT,'(16(1X,I6))')(YRLAP%NASM0(JJ),JJ=0,NSMAX)
  ENDIF
  WRITE(UNIT=NULOUT,FMT='('' YRLAP%NASN0'')')
  WRITE(UNIT=NULOUT,FMT='(16(1X,I6))')YRLAP%NASN0
  IF (.NOT.LELAM) THEN
    WRITE(UNIT=NULOUT,FMT='('' YRLAP%NSE0L '')')
    WRITE(UNIT=NULOUT,FMT='(16(1X,I6))')YRLAP%NSE0L
  ENDIF
ENDIF

!      -----------------------------------------------------------------

!*       2.    Initialize Laplacian operator and its inverse.
!              ----------------------------------------------

DO JN=1,NSMAX+2
  YRLAP%RLAPDI(JN)=REAL(-REAL(JN*(JN+1),JPKD)/(REAL(RA,JPKD)*REAL(RA,JPKD)),JPKS)
  YRLAP%RLAPIN(JN)=REAL(-(REAL(RA,JPKD)*REAL(RA,JPKD))/REAL(JN*(JN+1),JPKD),JPKS)
ENDDO
YRLAP%RLAPDI(0)=0._JPRB
YRLAP%RLAPIN(0)=0._JPRB
YRLAP%RLAPDI(-1)=0.0_JPRB
YRLAP%RLAPIN(-1)=0.0_JPRB

IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(UNIT=NULOUT,FMT='('' EIGEN-VALUES OF THE LAPLACIAN'')')
  WRITE(UNIT=NULOUT,FMT='('' TRANSFORMED SPHERE'')')
  WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')YRLAP%RLAPDI
  WRITE(UNIT=NULOUT,FMT='('' EIGEN-VALUES OF ITS INVERSE'')')
  WRITE(UNIT=NULOUT,FMT='('' TRANSFORMED SPHERE'')')
  WRITE(UNIT=NULOUT,FMT='(14(1X,E8.2))')YRLAP%RLAPIN
ENDIF

!      -----------------------------------------------------------------

!*       3.    Initialize arrays used in the Legendre transforms.
!              --------------------------------------------------

IF (.NOT.LELAM) THEN
  IC=1
  DO JMLOC=1,NUMP
    IM=YRLAP%MYMS(JMLOC)
    DO JN=IM,NSMAX
      YRLAP%NVALUE(IC  )=JN
      YRLAP%NVALUE(IC+1)=JN
      IC=IC+2
    ENDDO
  ENDDO

  !      -----------------------------------------------------------------

!*       4.    Spectral control variable and state variable relationship
!              ---------------------------------------------------------

! Global version is needed for control space calculations

  INSM=1
  DO JM=0,NSMAX
    YRLAP%NASM0G(JM)=INSM
    INSM=INSM+(NSMAX+1-JM)*2
  ENDDO

  IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
    WRITE(UNIT=NULOUT,FMT='('' YRLAP%NASM0G '')')
    WRITE(UNIT=NULOUT,FMT='(14(1X,I6))')YRLAP%NASM0G
  ENDIF


!  Define imaginary m=0 positions.

  DO JN=0,NSMAX
    YRLAP%NSPZERO(JN)=1+JN*2+1
  ENDDO

ENDIF

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)


!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SULAP',1,ZHOOK_HANDLE)
END SUBROUTINE SULAP
