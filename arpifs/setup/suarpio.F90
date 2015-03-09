SUBROUTINE SUARPIO(KINDEX)

!**** *SUARPIO*  - INITIALIZE ARPEGE INPUT-OUTPUT

!     Purpose.
!     --------
!        ARPEGE file: allocates and fills array NAGDIO.

!**   Interface.
!     ----------
!        *CALL* *SUARPIO*

!        Explicit arguments :
!        --------------------
!         KINDEX (input): 1 for input file, 2 for output file.

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*
!        Original: 96-01-26

!     Modifications.
!     --------------
!        R. El Khatib 02-05-16 : verboose control
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!        K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : NPRINTLEV, LOUTPUT, NSTRIN, NSTROUT
USE YOMOPH   , ONLY : YROPH

!-----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KINDEX

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: J
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUARPIO',0,ZHOOK_HANDLE)
ASSOCIATE(MAXFIELD=>YROPH%MAXFIELD)
!-----------------------------------------------------------------------

IF (.NOT.ALLOCATED(YROPH%NAGDIO)) THEN
  ALLOCATE(YROPH%NAGDIO(1,MAXFIELD))
  WRITE(NULOUT,9990) 'NAGDIO   ',SIZE(YROPH%NAGDIO),SHAPE(YROPH%NAGDIO)
ENDIF

YROPH%NAGDIO=-999

IF (KINDEX == 1) THEN   ! INPUT
  DO J=1,MAXFIELD
    YROPH%NAGDIO(1,J)=MOD(J-1,NSTRIN)+1
  ENDDO
ELSE                  ! OUTPUT
  DO J=1,MAXFIELD
    YROPH%NAGDIO(1,J)=MOD(J-1,NSTROUT)+1
  ENDDO
ENDIF

IF (LOUTPUT.AND.NPRINTLEV>1) THEN
  WRITE(NULOUT,*) ' SUARPIO WITH KINDEX=',KINDEX
  WRITE(NULOUT,*) ' NAGDIO:'
  WRITE(NULOUT,'(15(1X,I4))') YROPH%NAGDIO
ENDIF

!-----------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUARPIO',1,ZHOOK_HANDLE)
END SUBROUTINE SUARPIO
